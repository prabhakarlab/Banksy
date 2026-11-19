gram_fixture <- function() {
    set.seed(3)
    n <- 96L
    x <- matrix(rpois(18L * n, 1), 18L, n)
    x[1L, ] <- 6
    x[2L, 1L] <- 100
    x[3L, seq(1L, n, by = 3L)] <- 0
    dimnames(x) <- list(paste0("gene", seq_len(nrow(x))),
                        paste0("cell", seq_len(n)))
    group <- rep(c("a", "b", "c"), c(34L, 31L, 31L))
    order <- sample.int(n)
    list(x = as(Matrix::Matrix(x[, order], sparse = TRUE), "dgCMatrix"),
         locs = cbind(runif(n), runif(n)), group = group[order])
}

gram_overlap <- function(x, y) {
    min(svd(crossprod(qr.Q(qr(x)), qr.Q(qr(y))), nu = 0, nv = 0)$d)
}

gram_reference <- function(fixture, split_scale, cap, lambda) {
    x <- fixture$x
    group <- fixture$group
    idx <- unname(split(seq_len(ncol(x)), match(group, unique(group))))
    knn <- lapply(idx, function(i)
        list(Banksy:::computeNeighbors(fixture$locs[i, , drop = FALSE],
                                      k_geom = 5L, compute_phi = FALSE)))
    h <- matrix(0, nrow(x), ncol(x))
    for (i in seq_along(idx)) {
        cid <- idx[[i]]
        w <- Banksy:::.buildWeightMatrix(knn[[i]][[1L]], length(cid))
        h[, cid] <- as.matrix(x[, cid] %*% w)
    }
    z <- function(m) {
        out <- matrix(0, ncol(x), nrow(x))
        for (i in if (split_scale) idx else list(seq_len(ncol(x)))) {
            a <- t(as.matrix(m[, i, drop = FALSE]))
            sd <- apply(a, 2L, stats::sd)
            magnitude <- apply(abs(a), 2L, max)
            sd[sd <= 16 * .Machine$double.eps * magnitude] <- 1
            out[i, ] <- pmin(scale(a, center = TRUE, scale = sd), cap)
        }
        out
    }
    mat <- cbind(sqrt(1 - lambda) * z(x), sqrt(lambda) * z(h))
    list(mat = mat, svd = svd(mat), idx = idx, knn = knn)
}

test_that("Gram PCA matches a dense reference under split and global scaling", {
    f <- gram_fixture()
    for (split_scale in c(TRUE, FALSE)) {
        for (cap in c(Inf, 2)) {
            fits <- Banksy:::.runBanksyGram(f$x, f$locs, group = f$group, k_geom = 5L,
                npcs = 4L, lambda = c(0, 0.3, 1), chunk_size = 11L,
                split_scale = split_scale, scale_max = cap, verbose = FALSE)$fits
            for (lambda in c(0, 0.3, 1)) {
                fit <- fits[[paste0("PCA_M0_lam", lambda)]]
                ref <- gram_reference(f, split_scale, cap, lambda)
                expect_equal(unname(fit$stdev),
                    ref$svd$d[1:4] / sqrt(ncol(f$x) - 1L), tolerance = 1e-9)
                expect_equal(fit$total_var, sum(ref$mat^2) / (ncol(f$x) - 1L),
                             tolerance = 1e-9)
                expect_equal(unname(fit$embeddings),
                             unname(ref$mat %*% fit$loadings), tolerance = 1e-9)
                expect_gt(gram_overlap(fit$embeddings, ref$svd$u[, 1:4]), 0.999999)
                expect_identical(rownames(fit$embeddings), colnames(f$x))
            }
        }
    }
})

test_that("Gram and existing lazy solvers give the same leading subspace", {
    f <- gram_fixture()
    f$x[1L, ] <- 6 + seq_len(ncol(f$x)) %% 3L
    cap <- 2
    ref <- gram_reference(f, TRUE, cap, 0.3)
    fit <- Banksy:::.runBanksyGram(f$x, f$locs, group = f$group, k_geom = 5L, npcs = 4L,
                                  lambda = 0.3, scale_max = cap, verbose = FALSE)$fits[[1L]]
    backends <- c("cpp", "r")
    if (requireNamespace("BPCells", quietly = TRUE)) backends <- c(backends, "bpcells")
    for (backend in backends) {
        other <- Banksy:::.banksy_lazy_pca_core(f$x, group_knn = ref$knn,
            group_idx = ref$idx, lambda = 0.3, npcs = 4L, split_scale = TRUE,
            scale_max = cap, pca_backend = backend, verbose = FALSE)
        expect_gt(gram_overlap(fit$embeddings, other$embeddings), 0.999)
        expect_equal(unname(fit$stdev), unname(other$stdev), tolerance = 1e-4)
        expect_equal(other$total_var, fit$total_var, tolerance = 1e-9)
    }
})

test_that("reported PCA variance includes all features", {
    f <- gram_fixture()
    f$x[3L, f$group == "b"] <- 0
    se <- SpatialExperiment::SpatialExperiment(assays = list(data = f$x),
        spatialCoords = f$locs, colData = S4Vectors::DataFrame(group = f$group))
    for (split_scale in c(TRUE, FALSE)) {
        for (cap in c(Inf, 2)) {
            ref <- gram_reference(f, split_scale, cap, 0.3)
            total_var <- sum(ref$mat^2) / (ncol(f$x) - 1L)
            fit <- Banksy:::.banksy_lazy_pca_core(f$x, group_knn = ref$knn,
                group_idx = ref$idx, lambda = 0.3, npcs = 4L, split_scale = split_scale,
                scale_max = cap, device = "cpu", verbose = FALSE)
            expect_equal(fit$total_var, total_var, tolerance = 1e-9)
        }
        fit <- runBanksyPCA(se, group = "group", k_geom = 5L, lambda = 0.3,
            npcs = 4L, split_scale = split_scale, verbose = FALSE)
        ref <- gram_reference(f, split_scale, Inf, 0.3)
        scores <- SingleCellExperiment::reducedDim(fit, 1L)
        expect_equal(ncol(scores), 4L)
        expect_equal(attr(scores, "percentVar"),
            100 * ref$svd$d[1:4]^2 / sum(ref$mat^2), tolerance = 1e-5)
    }
})

test_that("Gram reuses a single sample across all passes", {
    f <- gram_fixture()
    f$group <- rep("a", ncol(f$x))
    source <- Banksy:::.gram_source(f$x, f$locs, NULL)
    read_sample <- source$data
    reads <- 0L
    source$data <- function(i) {
        reads <<- reads + 1L
        read_sample(i)
    }
    dirs <- list(graphs = withr::local_tempdir(), output = NULL)
    fit <- Banksy:::.gram_run(source, lambda = 0.3, npcs = 4L, split_scale = FALSE,
        scale_max = 2, k_geom = 5L, spatial_mode = "kNN_median", chunk_size = 11L,
        dirs = dirs, verbose = FALSE, accelerator = NULL, workers = 1L)$fits[[1L]]
    ref <- gram_reference(f, FALSE, 2, 0.3)
    expect_equal(reads, 1L)
    expect_length(list.files(dirs$graphs), 0L)
    expect_identical(rownames(fit$embeddings), colnames(f$x))
    expect_equal(unname(fit$embeddings), unname(ref$mat %*% fit$loadings), tolerance = 1e-9)
    expect_gt(gram_overlap(fit$embeddings, ref$svd$u[, 1:4]), 0.999999)
})

test_that("Gram chooses a worker count for disk-backed samples", {
    count <- Banksy:::.gram_worker_count
    expect_identical(count(NULL, 8L, TRUE, 8L), 8L)
    expect_identical(count(NULL, 20L, TRUE, 16L), 8L)
    expect_identical(count(NULL, 8L, TRUE, 2L), 2L)
    expect_identical(count(NULL, 2L, TRUE, 8L), 2L)
    expect_identical(count(NULL, 8L, FALSE, 8L), 1L)
    expect_identical(count(1L, 8L, TRUE, 8L), 1L)
    expect_identical(count(8L, 8L, TRUE, 8L), 8L)
    expect_identical(count(8L, 3L, TRUE, 8L), 3L)
    expect_error(count(2L, 8L, FALSE, 8L), "multiple workers require sample paths")
})

test_that("Gram streams BPCells samples and writes recoverable score files", {
    skip_if_not_installed("BPCells")
    f <- gram_fixture()
    idx <- unname(split(seq_len(ncol(f$x)), match(f$group, unique(f$group))))
    work <- withr::local_tempdir()
    stores <- loc_files <- character(length(idx))
    for (i in seq_along(idx)) {
        stores[i] <- file.path(work, paste0("matrix-", i))
        loc_files[i] <- file.path(work, paste0("coords-", i, ".rds"))
        BPCells::write_matrix_dir(f$x[, idx[[i]]], stores[i])
        saveRDS(f$locs[idx[[i]], , drop = FALSE], loc_files[i])
    }
    sample_args <- list(samples = as.list(stores), coordinates = as.list(loc_files),
        npcs = 4L, k_geom = 5L, pca_backend = "gram", workers = 2L, verbose = FALSE)
    result <- do.call(runBanksyPCA, c(sample_args, list(output_dir = file.path(work, "scores"))))
    manifest <- readRDS(file.path(result$output_dir, "manifest.rds"))
    expect_identical(result, manifest)
    expect_identical(manifest$workers, 2L)
    expect_null(manifest$fits[[1L]]$embeddings)
    blocks <- lapply(file.path(result$output_dir, result$fits[[1L]]$score_files), readRDS)
    expect_equal(unlist(lapply(blocks, `[[`, "cell_index")), seq_len(ncol(f$x)))
    memory <- Banksy:::.runBanksyGram(f$x, f$locs, group = f$group, npcs = 4L, k_geom = 5L,
                                     verbose = FALSE)$fits[[1L]]$embeddings
    stored <- do.call(rbind, lapply(blocks, `[[`, "scores"))
    expect_identical(rownames(stored), colnames(f$x)[unlist(idx)])
    expect_gt(gram_overlap(stored, memory[rownames(stored), ]), 0.999999)
    expect_error(do.call(runBanksyPCA, c(sample_args, list(output_dir = result$output_dir))),
                 "new directory")
    expect_false(any(c("runBanksyGram", ".runBanksyGram") %in% getNamespaceExports("Banksy")))

    withr::local_envvar(c(OMP_NUM_THREADS = "4", OPENBLAS_NUM_THREADS = "4",
                          MKL_NUM_THREADS = "1"))
    sample_args$workers <- NULL
    clipped <- do.call(runBanksyPCA, c(sample_args, list(split_scale = FALSE,
        scale_max = 2, output_dir = file.path(work, "clipped-scores"))))
    expect_identical(clipped$workers, min(length(idx), Banksy:::.gram_cpu_budget()))
    clipped_files <- file.path(clipped$output_dir, clipped$fits[[1L]]$score_files)
    clipped_scores <- do.call(rbind, lapply(clipped_files, function(path) readRDS(path)$scores))
    ref <- gram_reference(f, FALSE, 2, 0.2)
    expect_gt(gram_overlap(clipped_scores, ref$svd$u[unlist(idx), 1:4]), 0.999999)

    lib <- Sys.getenv("BANKSY_GRAM_CUDA_LIB")
    if (nzchar(lib) && file.exists(lib)) {
        sample_args$device <- "cuda"
        sample_args$workers <- 2L
        gpu <- do.call(runBanksyPCA,
            c(sample_args, list(output_dir = file.path(work, "gpu-scores"))))
        gpu_files <- file.path(gpu$output_dir, gpu$fits[[1L]]$score_files)
        gpu_scores <- do.call(rbind, lapply(gpu_files, function(path) readRDS(path)$scores))
        expect_identical(rownames(gpu_scores), rownames(stored))
        expect_gt(gram_overlap(gpu_scores, stored), 0.999999)

        gpu_clipped <- do.call(runBanksyPCA, c(sample_args, list(split_scale = FALSE,
            scale_max = 2, chunk_size = 11L, output_dir = file.path(work, "gpu-clipped"))))
        fit <- gpu_clipped$fits[[1L]]
        files <- file.path(gpu_clipped$output_dir, fit$score_files)
        scores <- do.call(rbind, lapply(files, function(path) readRDS(path)$scores))
        expect_identical(rownames(scores), rownames(stored))
        expect_equal(unname(scores), unname(ref$mat[unlist(idx), ] %*% fit$loadings),
                     tolerance = 1e-9)

        gpu_split <- do.call(runBanksyPCA, c(sample_args, list(scale_max = 2,
            chunk_size = 11L, output_dir = file.path(work, "gpu-split"))))
        fit <- gpu_split$fits[[1L]]
        files <- file.path(gpu_split$output_dir, fit$score_files)
        scores <- do.call(rbind, lapply(files, function(path) readRDS(path)$scores))
        ref <- gram_reference(f, TRUE, 2, 0.2)
        expect_identical(rownames(scores), rownames(stored))
        expect_equal(fit$stdev, ref$svd$d[1:4] / sqrt(ncol(f$x) - 1L), tolerance = 1e-9)
        expect_equal(unname(scores), unname(ref$mat[unlist(idx), ] %*% fit$loadings),
                     tolerance = 1e-9)
    }
})

test_that("runBanksyPCA exposes Gram PCA for Experiment objects", {
    f <- gram_fixture()
    se <- SpatialExperiment::SpatialExperiment(assays = list(data = f$x),
        spatialCoords = f$locs, colData = S4Vectors::DataFrame(group = f$group))
    a <- runBanksyPCA(se, lambda = c(0.2, 0.8), group = "group", k_geom = 5,
                      npcs = 4L, pca_backend = "gram", verbose = FALSE,
                      spatial_mode = "kNN_rn", n = 2)
    expect_identical(SingleCellExperiment::reducedDimNames(a),
                     c("PCA_M0_lam0.2", "PCA_M0_lam0.8"))
    expect_true(all(is.finite(SingleCellExperiment::reducedDim(a, 1))))
})

test_that("CPU and CUDA accumulate equivalent Gram matrices and scores", {
    lib <- Sys.getenv("BANKSY_GRAM_CUDA_LIB")
    skip_if(!nzchar(lib) || !file.exists(lib), "Gram CUDA library not built")
    f <- gram_fixture()
    for (split_scale in c(TRUE, FALSE)) {
        for (cap in c(Inf, 2)) {
            args <- list(f$x, f$locs, group = f$group, k_geom = 5L, npcs = 4L,
                         lambda = 0.3, split_scale = split_scale, scale_max = cap,
                         chunk_size = 11L, verbose = FALSE)
            cpu <- do.call(Banksy:::.runBanksyGram, args)$fits[[1L]]
            gpu <- do.call(Banksy:::.runBanksyGram, c(args, list(device = "cuda")))$fits[[1L]]
            ref <- gram_reference(f, split_scale, cap, 0.3)
            expect_equal(gpu$total_var, cpu$total_var, tolerance = 1e-9)
            expect_equal(gpu$stdev, cpu$stdev, tolerance = 1e-9)
            expect_gt(gram_overlap(gpu$embeddings, cpu$embeddings), 0.999999)
            expect_equal(unname(gpu$embeddings),
                         unname(ref$mat %*% gpu$loadings), tolerance = 1e-9)
        }
    }
})

test_that("Gram builds the same median-weighted graph directly", {
    f <- gram_fixture()
    source <- Banksy:::.gram_source(f$x, f$locs, NULL)
    for (k in c(4L, 5L, 15L)) {
        graph <- Banksy:::.gram_weights(source, 1L, ncol(f$x), k, "kNN_median")
        knn <- Banksy:::computeNeighbors(f$locs, k_geom = k, compute_phi = FALSE)
        ref <- Banksy:::.buildWeightMatrix(knn, ncol(f$x))
        expect_identical(graph@i, ref@i)
        expect_identical(graph@p, ref@p)
        expect_equal(graph@x, ref@x, tolerance = 1e-14)
    }
})

test_that("Disk-backed Gram workers return scores in the original cell order", {
    skip_if_not_installed("BPCells")
    f <- gram_fixture()
    disk <- BPCells::write_matrix_dir(f$x, file.path(withr::local_tempdir(), "matrix"))
    disk <- log1p(disk)[-4L, , drop = FALSE]
    fit <- function(x, workers = NULL, device = "cpu") {
        Banksy:::.runBanksyGram(x, f$locs, group = f$group, npcs = 4L,
            k_geom = 5L, scale_max = 2, workers = workers, verbose = FALSE,
            parallel_bpcells = TRUE, gpu_scaling = TRUE, device = device)
    }
    ref <- fit(as(disk, "dgCMatrix"))$fits[[1L]]
    parallel <- fit(disk, workers = 2L)
    expect_identical(parallel$workers, 2L)
    devices <- "cpu"
    lib <- Sys.getenv("BANKSY_GRAM_CUDA_LIB")
    if (nzchar(lib) && file.exists(lib)) devices <- c(devices, "cuda")
    for (device in devices) {
        scores <- if (device == "cpu") parallel else fit(disk, 2L, device)
        scores <- scores$fits[[1L]]
        expect_identical(rownames(scores$embeddings), colnames(f$x))
        expect_equal(scores$stdev, ref$stdev, tolerance = 1e-9)
        expect_gt(gram_overlap(scores$embeddings, ref$embeddings), 0.999999)
    }
})

test_that("runBanksyPCA stores a disk score manifest for experiment objects", {
    skip_if_not_installed("BPCells")
    f <- gram_fixture()
    work <- withr::local_tempdir()
    disk <- BPCells::write_matrix_dir(f$x, file.path(work, "expression"))
    se <- SpatialExperiment::SpatialExperiment(assays = list(data = disk),
        spatialCoords = f$locs, colData = S4Vectors::DataFrame(group = f$group))
    run <- function(...) runBanksyPCA(se, assay_name = "data", group = "group",
        pca_backend = "gram", npcs = 4L, k_geom = 5L, scale_max = 2, verbose = FALSE, ...)
    memory <- SingleCellExperiment::reducedDim(run(), "PCA_M0_lam0.2")
    result <- run(output_dir = file.path(work, "scores"), workers = 2L)
    manifest <- readRDS(S4Vectors::metadata(result)$BANKSY_params$score_manifest)
    expect_length(SingleCellExperiment::reducedDimNames(result), 0L)
    expect_identical(manifest$workers, 2L)
    files <- file.path(manifest$output_dir, manifest$fits[[1L]]$score_files)
    parts <- lapply(files, readRDS)
    indices <- unlist(lapply(parts, `[[`, "cell_index"))
    scores <- do.call(rbind, lapply(parts, `[[`, "scores"))
    expect_identical(rownames(scores), rownames(memory)[indices])
    expect_gt(gram_overlap(scores, memory[indices, ]), 0.999999)
})

test_that("Sparse CPU accumulation matches the dense cross-products", {
    set.seed(4)
    genes <- 128L
    cells <- 67L
    available <- sample.int(genes * cells, 2L * cells)
    x <- Matrix::sparseMatrix(
        i = (available - 1L) %% genes + 1L, j = (available - 1L) %/% genes + 1L,
        x = runif(length(available)), dims = c(genes, cells))
    source <- Banksy:::.gram_source(x, cbind(runif(cells), runif(cells)), NULL)
    w <- Banksy:::.gram_weights(source, 1L, cells, 5L, "kNN_median")
    h <- as.matrix(x %*% w)
    blocks <- Banksy:::.gram_blocks(x, w, 19L)
    own <- tcrossprod(as.matrix(x))
    nbr <- tcrossprod(h)
    own[upper.tri(own)] <- nbr[upper.tri(nbr)] <- 0
    expect_equal(blocks$own, own, tolerance = 1e-12)
    expect_equal(blocks$cross, tcrossprod(as.matrix(x), h), tolerance = 1e-12)
    expect_equal(blocks$nbr, nbr, tolerance = 1e-12)
})
