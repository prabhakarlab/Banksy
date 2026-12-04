test_that("spatial tiles preserve the exact neighbor graph", {
    coords <- as.matrix(expand.grid(x = 1:14, y = 1:9))
    expected <- .medianWeightMatrix(coords, 5L)
    observed <- .banksy_tiled_weights(coords, 7L, 5L)
    expect_identical(observed@p, expected@p)
    expect_identical(observed@i, expected@i)
    expect_identical(observed@x, expected@x)
})

test_that("a narrow retry finds neighbors outside the first box", {
    set.seed(27)
    coords <- rbind(cbind(runif(140L), runif(140L)),
                    cbind(runif(35L, max = 4), runif(35L)))
    k <- 8L
    expected <- .medianWeightMatrix(coords, k)
    plan <- banksy_tile_plan(coords, 5L)
    lower <- apply(plan$lower, 2L, min)
    upper <- apply(plan$upper, 2L, max)
    for (i in seq_along(plan$cores)) {
        neighbors <- .banksy_tile_neighbors(coords, plan, i, k, 0.01, lower, upper)
        observed <- banksy_gram_median_weights(neighbors$id, neighbors$dist)
        reference <- expected[, plan$cores[[i]], drop = FALSE]
        expect_identical(observed$p, reference@p)
        expect_identical(observed$i, reference@i)
        expect_equal(observed$x, reference@x, tolerance = 1e-12)
    }
})

test_that("a thin tile uses spacing along its long axis", {
    coords <- cbind(seq_len(120L), 0)
    expect_equal(.banksy_tile_spacing(c(119, 0), 8L, 120L), 119 * 8 / 120)
    expected <- .medianWeightMatrix(coords, 8L)
    observed <- .banksy_tiled_weights(coords, 6L, 8L)
    expect_identical(observed@i, expected@i)
    expect_identical(observed@x, expected@x)
})

test_that("Gram and Lanczos preserve global PCA across tile boundaries", {
    set.seed(18)
    n <- 128L
    coords <- cbind(x = runif(n), y = runif(n))
    x <- Matrix::rsparsematrix(30L, n, 0.2)
    dimnames(x) <- list(paste0("g", seq_len(nrow(x))), paste0("cell", seq_len(n)))
    rownames(coords) <- colnames(x)
    idx <- c(20L, 100L, 5L, 12L)
    expect_identical(.banksy_tile_sparse_view(x, idx), x[, idx, drop = FALSE])
    buffer <- list(i = integer(length(x@x)), x = numeric(length(x@x)))
    for (cells in list(idx, rev(idx[1:3]))) {
        tile <- .banksy_tile_sparse_view(x, cells, buffer)
        expect_true(methods::validObject(tile))
        expect_identical(as.matrix(tile), as.matrix(x[, cells, drop = FALSE]))
    }
    se <- SpatialExperiment::SpatialExperiment(assays = list(data = x),
                                              spatialCoords = coords)
    for (solver in c("cpp", "gram")) {
        for (cap in c(Inf, 2)) {
            fit <- function(tiles) runBanksyPCA(
                se, lambda = 0.2, npcs = 4L, k_geom = 8L, scale_max = cap,
                pca_backend = solver, spatial_tiles = tiles, verbose = FALSE)
            expected <- reducedDim(fit(NULL), "PCA_M0_lam0.2")
            observed <- reducedDim(fit(5L), "PCA_M0_lam0.2")
            expect_identical(dimnames(observed), dimnames(expected))
            signs <- sign(colSums(expected * observed))
            expect_equal(unname(sweep(observed, 2L, signs, "*")),
                         unname(expected), tolerance = 1e-5, ignore_attr = TRUE)
        }
    }
})

test_that("tiled Gram restores BPCells scores in the original cell order", {
    skip_if_not_installed("BPCells")
    set.seed(20)
    n <- 90L
    coords <- cbind(x = runif(n), y = runif(n))
    x <- Matrix::rsparsematrix(12L, n, 0.03)
    dimnames(x) <- list(paste0("g", seq_len(nrow(x))), paste0("cell", seq_len(n)))
    rownames(coords) <- colnames(x)
    dir <- withr::local_tempdir()
    path <- file.path(dir, "expression")
    BPCells::write_matrix_dir(x, path)
    disk <- BPCells::open_matrix_dir(path)
    expect_identical(.asDgCMatrix(disk), as(disk, "dgCMatrix"))
    expect_equal(.gram_expression_density(disk), length(x@x) / length(x))
    se <- SpatialExperiment::SpatialExperiment(assays = list(data = disk),
                                              spatialCoords = coords)
    fit <- function(output_dir) runBanksyPCA(se, lambda = 0.2, npcs = 4L,
        pca_backend = "gram", k_geom = 5L, spatial_tiles = 5L,
        verbose = FALSE, output_dir = output_dir)
    expected <- reducedDim(fit(NULL), "PCA_M0_lam0.2")
    output <- file.path(dir, "scores")
    saved <- fit(output)
    manifest <- readRDS(metadata(saved)$BANKSY_params$score_manifest)
    observed <- .gram_read_scores(output, manifest$fits[[1L]], n, 4L)
    expect_identical(dimnames(observed), dimnames(expected))
    expect_equal(as.vector(observed), as.vector(expected), tolerance = 1e-12)
})
