# Test funcs. in lazy.R

library(SummarizedExperiment)
library(SingleCellExperiment)
library(SpatialExperiment)

data(rings)
# Order cells by group so the per-group reference keeps the same column order
spe <- rings[, order(rings$cluster)]

npcs <- 10L
lambda <- 0.2
k_geom <- 15L
# Groups are a quarter of the object, so use a smaller neighborhood
k_geom_group <- 5L

# Smallest singular value of the leading-k bases' crossprod: 1 means the two
# embeddings span the same subspace. PC sign and the order of near-degenerate
# PCs are arbitrary, so compare subspaces, not embeddings.
subspace_overlap <- function(e1, e2, k = k_cmp) {
    q1 <- qr.Q(qr(scale(e1[, seq_len(k), drop = FALSE], scale = FALSE)))
    q2 <- qr.Q(qr(scale(e2[, seq_len(k), drop = FALSE], scale = FALSE)))
    min(svd(crossprod(q1, q2))$d)
}

# Drop the trailing PCs: they sit at the edge of the Krylov subspace and are
# least converged, and rings has signal in only ~n_rings directions, so beyond
# that the spectrum is near-degenerate and the span is ill-determined.
k_cmp <- npcs - 2L

# Dense reference: materialize the BANKSY matrix, then irlba
dense_pca <- function(se, ...) {
    suppressMessages(runBanksyPCA(
        se, assay_name = "counts", lazy = FALSE, lambda = lambda,
        npcs = npcs, seed = 1000, verbose = FALSE, ...
    ))
}

lazy_pca <- function(se, ...) {
    suppressMessages(runBanksyPCA(
        se, assay_name = "counts", lazy = TRUE, lambda = lambda,
        npcs = npcs, verbose = FALSE, ...
    ))
}

pca_name <- sprintf("PCA_M0_lam%s", lambda)

test_that("Lanczos restart updates only the retained basis columns", {
    set.seed(42L)
    n <- 519L
    basis <- matrix(rnorm(n * 11L), n, 11L)
    rotation <- matrix(rnorm(11L * 5L), 11L, 5L)
    scale <- seq_len(5L) / 3
    expected <- basis %*% rotation
    buffer <- basis * 1
    Banksy:::lanczos_extract(buffer, rotation, n, inplace = TRUE)
    expect_equal(buffer[, 1:5], expected, tolerance = 1e-14)
    expect_identical(buffer[, 6:11], basis[, 6:11])
    scores <- Banksy:::lanczos_extract(basis, rotation, n, scale = scale)
    expect_equal(scores, sweep(expected, 2L, scale, `*`), tolerance = 1e-14)
})

test_that("lazy PCA matches the dense path", {
    ref <- computeBanksy(spe, assay_name = "counts", compute_agf = FALSE,
                         k_geom = k_geom, verbose = FALSE)
    e_dense <- reducedDim(dense_pca(ref), pca_name)

    for (backend in c("cpp", "r")) {
        e_lazy <- reducedDim(
            lazy_pca(spe, k_geom = k_geom, pca_backend = backend), pca_name)
        expect_equal(dim(e_lazy), dim(e_dense))
        expect_gt(subspace_overlap(e_dense, e_lazy), 0.99)
        expect_equal(attr(e_lazy, "percentVar")[seq_len(k_cmp)],
                     attr(e_dense, "percentVar")[seq_len(k_cmp)], tolerance = 1e-5)
    }
})

test_that("lazy PCA matches the dense path per group", {
    # The dense path computes one kNN over all cells, so build the per-group
    # reference group by group. Overwrite H0 in place rather than cbind-ing:
    # keeps the column order and avoids SpatialExperiment's cbind method.
    ref <- computeBanksy(spe, assay_name = "counts", compute_agf = FALSE,
                         k_geom = k_geom_group, verbose = FALSE)
    h0 <- assay(ref, "H0")
    for (cid in split(seq_len(ncol(spe)), spe$cluster)) {
        sub <- computeBanksy(spe[, cid], assay_name = "counts",
                             compute_agf = FALSE, k_geom = k_geom_group,
                             verbose = FALSE)
        h0[, cid] <- as.matrix(assay(sub, "H0"))
    }
    assay(ref, "H0") <- h0

    # split_scale = FALSE: per-group neighborhoods, one global z-scaling
    e_dense <- reducedDim(dense_pca(ref), pca_name)
    e_lazy <- reducedDim(
        lazy_pca(spe, group = "cluster", split_scale = FALSE,
                 k_geom = k_geom_group), pca_name)
    expect_gt(subspace_overlap(e_dense, e_lazy), 0.99)

    # split_scale = TRUE: features z-scaled within each group
    e_dense <- reducedDim(dense_pca(ref, group = "cluster"), pca_name)
    e_lazy <- reducedDim(
        lazy_pca(spe, group = "cluster", split_scale = TRUE,
                 k_geom = k_geom_group), pca_name)
    expect_gt(subspace_overlap(e_dense, e_lazy), 0.99)
})

test_that("lazy PCA gives expected output", {
    se <- lazy_pca(spe, k_geom = k_geom)
    expect_equal(dim(reducedDim(se, pca_name)), c(ncol(spe), npcs))
    expect_in("percentVar", names(attributes(reducedDim(se, pca_name))))
    expect_equal(metadata(se)$BANKSY_params$npcs, npcs)
})

test_that("lazy PCA does not require computeBanksy", {
    expect_false("H0" %in% assayNames(spe))
    expect_error(dense_pca(spe))
    se <- lazy_pca(spe, k_geom = k_geom)
    expect_true(pca_name %in% reducedDimNames(se))
})

test_that("lazy PCA is deterministic", {
    # Both backends start from a fixed vector, so repeated runs are identical
    # without a seed and the caller's RNG stream is untouched
    for (backend in c("cpp", "r")) {
        e1 <- reducedDim(lazy_pca(spe, k_geom = k_geom,
                                  pca_backend = backend), pca_name)
        e2 <- reducedDim(lazy_pca(spe, k_geom = k_geom,
                                  pca_backend = backend), pca_name)
        expect_identical(e1, e2)
    }
    set.seed(1); before <- .Random.seed
    invisible(lazy_pca(spe, k_geom = k_geom))
    expect_identical(before, .Random.seed)
})

test_that("lazy PCA seed varies the start reproducibly", {
    plain <- reducedDim(lazy_pca(spe, k_geom = k_geom), pca_name)
    s1 <- reducedDim(lazy_pca(spe, k_geom = k_geom, seed = 1000), pca_name)
    s2 <- reducedDim(lazy_pca(spe, k_geom = k_geom, seed = 1000), pca_name)
    s3 <- reducedDim(lazy_pca(spe, k_geom = k_geom, seed = 2000), pca_name)
    expect_identical(s1, s2)
    expect_false(identical(s1, s3))
    expect_false(identical(plain, s1))
    # a different start, but the same dominant subspace
    expect_gt(subspace_overlap(plain, s1), 0.99)
    expect_gt(subspace_overlap(s1, s3), 0.99)
})

test_that(".banksy_lazy_pca_core still matches setup + solve", {
    # The single-shot wrapper must match the split it delegates to
    locs <- Banksy:::getLocs(spe, NULL)
    knn <- list(Banksy:::computeNeighbors(locs, spatial_mode = "kNN_median",
                                          k_geom = k_geom, verbose = FALSE))
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")

    via_core <- suppressMessages(Banksy:::.banksy_lazy_pca_core(
        counts, knn_list = knn, lambda = lambda, npcs = npcs,
        verbose = FALSE))

    op <- suppressMessages(Banksy:::.banksy_lazy_setup(
        counts, knn_list = knn, verbose = FALSE))
    via_split <- suppressMessages(Banksy:::.banksy_lazy_solve(
        op, lambda = lambda, npcs = npcs, verbose = FALSE))

    expect_identical(via_core$embeddings, via_split$embeddings)
    expect_identical(via_core$stdev, via_split$stdev)
    expect_identical(via_core$total_var, via_split$total_var)

    # the operator carries no lambda until a solve sets one
    expect_null(op$lam)
})

test_that("the operator batches columns and factors out lambda", {
    # k columns at once must cost one pass, not k
    locs <- Banksy:::getLocs(spe, NULL)
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    nc <- ncol(counts)
    ng <- nrow(counts)
    set.seed(7)

    ops <- list(
        ungrouped = suppressMessages(Banksy:::.banksy_lazy_setup(
            counts,
            knn_list = list(Banksy:::computeNeighbors(
                locs, spatial_mode = "kNN_median", k_geom = k_geom,
                verbose = FALSE)),
            verbose = FALSE)))

    cid <- split(seq_len(nc), spe$cluster)
    gknn <- lapply(cid, function(ci) list(Banksy:::computeNeighbors(
        locs[ci, , drop = FALSE], spatial_mode = "kNN_median",
        k_geom = k_geom_group, verbose = FALSE)))
    for (ss in c(TRUE, FALSE)) {
        ops[[paste0("grouped_split", ss)]] <- suppressMessages(
            Banksy:::.banksy_lazy_setup(
                counts, group_knn = gknn, group_idx = unname(cid),
                split_scale = ss, verbose = FALSE))
    }

    for (nm in names(ops)) {
        op <- ops[[nm]]
        op$lam <- Banksy:::getLambdas(0.2, n_harmonics = 1)

        # (a) k columns at once == k separate single-column calls
        xf <- matrix(rnorm(nc * 3), nc, 3)
        batched <- Banksy:::.banksy_lazy_mult(op, xf)
        separate <- do.call(cbind, lapply(seq_len(3), function(j)
            Banksy:::.banksy_lazy_mult(op, xf[, j, drop = FALSE])))
        expect_equal(batched, separate, info = nm)

        xa <- matrix(rnorm(2 * ng * 3), 2 * ng, 3)
        batched_t <- Banksy:::.banksy_lazy_mult(op, xa, transpose = TRUE)
        separate_t <- do.call(cbind, lapply(seq_len(3), function(j)
            Banksy:::.banksy_lazy_mult(op, xa[, j, drop = FALSE],
                                       transpose = TRUE)))
        expect_equal(batched_t, separate_t, info = nm)

        # (b) lambda factors out
        unit <- op
        unit$lam <- c(1, 1)
        raw <- Banksy:::.banksy_lazy_mult(unit, xf)
        rescaled <- rbind(op$lam[1] * raw[seq_len(ng), , drop = FALSE],
                          op$lam[2] * raw[ng + seq_len(ng), , drop = FALSE])
        expect_equal(rescaled, batched, info = nm)
    }
})

test_that("the BPCells backend reproduces the SVD solve", {
    skip_if_not_installed("BPCells")
    # Must agree with the default solver on the same data
    locs <- Banksy:::getLocs(spe, NULL)
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    knn <- list(Banksy:::computeNeighbors(locs, spatial_mode = "kNN_median",
                                          k_geom = k_geom, verbose = FALSE))
    cid <- split(seq_len(ncol(counts)), spe$cluster)
    gknn <- lapply(cid, function(ci) list(Banksy:::computeNeighbors(
        locs[ci, , drop = FALSE], spatial_mode = "kNN_median",
        k_geom = k_geom_group, verbose = FALSE)))

    cfgs <- list(
        ungrouped = list(knn_list = knn),
        grouped_split = list(group_knn = gknn, group_idx = unname(cid),
                             split_scale = TRUE),
        grouped_nosplit = list(group_knn = gknn, group_idx = unname(cid),
                               split_scale = FALSE))

    # scale_max must give the same answer as the cpp path
    for (nm in names(cfgs)) {
        for (sm in c(Inf, 10)) {
            args <- c(list(counts, lambda = lambda, npcs = npcs,
                           scale_max = sm, verbose = FALSE), cfgs[[nm]])
            ref <- suppressMessages(do.call(
                Banksy:::.banksy_lazy_pca_core,
                c(args, list(pca_backend = "cpp"))))
            got <- suppressMessages(do.call(
                Banksy:::.banksy_bpcells_pca, args))
            lbl <- paste0(nm, " scale_max=", sm)

            expect_equal(dim(got$embeddings), dim(ref$embeddings), info = lbl)
            expect_equal(rownames(got$embeddings), rownames(ref$embeddings),
                         info = lbl)
            expect_equal(got$stdev, ref$stdev, tolerance = 1e-3, info = lbl)
            expect_gt(subspace_overlap(got$embeddings, ref$embeddings), 0.99)
        }
    }
})

test_that("lazy PCA rejects the AGF", {
    expect_error(lazy_pca(spe, use_agf = TRUE, k_geom = k_geom))
    expect_error(lazy_pca(spe, M = 1, k_geom = k_geom))
})

test_that("lazy PCA rejects empty groups", {
    # unique() keeps NA but no cell matches it, giving a zero-sized group
    spe_na <- spe
    spe_na$cluster[1] <- NA
    expect_error(
        lazy_pca(spe_na, group = "cluster", k_geom = k_geom_group),
        "no cells"
    )
})

test_that("lazy PCA validates the compute device", {
    expect_error(runBanksyPCA(spe, device = "gpu"), "arg.*cpu.*cuda")
    expect_error(runBanksyPCA(spe, lazy = FALSE, device = "cuda"), "CUDA requires lazy")
    for (backend in c("r", "bpcells")) {
        expect_error(runBanksyPCA(spe, pca_backend = backend, device = "cuda"),
                     "CUDA requires pca_backend")
    }
    withr::local_envvar(c(BANKSY_CUSPARSE_LIB = ""))
    expect_error(runBanksyPCA(spe, group = "cluster", device = "cuda",
        k_geom = k_geom_group, npcs = npcs, verbose = FALSE),
        "BANKSY_CUSPARSE_LIB unset")
})

test_that("the cuSPARSE operator matches the CPU kernels", {
    lib <- Sys.getenv("BANKSY_CUSPARSE_LIB", unset = "")
    skip_if(!nzchar(lib) || !file.exists(lib), "cuSPARSE library not built")
    locs <- Banksy:::getLocs(spe, NULL)
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    cid <- split(seq_len(ncol(counts)), spe$cluster)
    gknn <- lapply(cid, function(ci) list(Banksy:::computeNeighbors(
        locs[ci, , drop = FALSE], spatial_mode = "kNN_median",
        k_geom = k_geom_group, verbose = FALSE)))
    for (ss in c(TRUE, FALSE)) {
        op <- suppressMessages(Banksy:::.banksy_lazy_setup(
            counts, group_knn = gknn, group_idx = unname(cid),
            split_scale = ss, scale_max = 10, verbose = FALSE))
        cpu <- suppressMessages(Banksy:::.banksy_lazy_solve(
            op, lambda = lambda, npcs = npcs, device = "cpu", verbose = FALSE))
        expect_false(Banksy:::banksy_gpu_status()$used)
        gpu <- suppressMessages(Banksy:::.banksy_lazy_solve(
            op, lambda = lambda, npcs = npcs, device = "cuda", verbose = FALSE))
        expect_true(Banksy:::banksy_gpu_status()$used)
        expect_equal(gpu$stdev, cpu$stdev, tolerance = 1e-6,
                     info = paste("split_scale =", ss))
        expect_gt(subspace_overlap(gpu$embeddings, cpu$embeddings), 0.99)
    }
})

test_that("compute_phi = FALSE changes nothing the M=0 path reads", {
    locs <- Banksy:::getLocs(spe, NULL)
    with_phi <- Banksy:::computeNeighbors(
        locs, spatial_mode = "kNN_median", k_geom = k_geom, verbose = FALSE)
    no_phi <- Banksy:::computeNeighbors(
        locs, spatial_mode = "kNN_median", k_geom = k_geom, verbose = FALSE,
        compute_phi = FALSE)

    # phi is the only difference, and it is absent rather than wrong
    expect_true("phi" %in% colnames(with_phi))
    expect_false("phi" %in% colnames(no_phi))
    for (col in c("from", "to", "weight"))
        expect_identical(no_phi[[col]], with_phi[[col]], info = col)

    # W is what the M=0 operator is built from
    n <- nrow(locs)
    expect_identical(Banksy:::.buildWeightMatrix(no_phi, n),
                     Banksy:::.buildWeightMatrix(with_phi, n))
})

test_that("skipping phi leaves the lazy M=0 embedding unchanged", {
    # The embedding must be unaffected, not merely the column absent
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    locs   <- Banksy:::getLocs(spe, NULL)
    cid    <- split(seq_len(ncol(counts)), spe$cluster)

    mk <- function(phi) lapply(cid, function(ci)
        list(Banksy:::computeNeighbors(
            locs[ci, , drop = FALSE], spatial_mode = "kNN_median",
            k_geom = k_geom_group, verbose = FALSE, compute_phi = phi)))

    run <- function(phi) {
        op <- suppressMessages(Banksy:::.banksy_lazy_setup(
            counts, group_knn = mk(phi), group_idx = unname(cid),
            split_scale = TRUE, scale_max = 10, verbose = FALSE))
        suppressMessages(Banksy:::.banksy_lazy_solve(
            op, lambda = lambda, npcs = npcs, verbose = FALSE))
    }
    ref <- run(TRUE); got <- run(FALSE)

    expect_equal(got$stdev, ref$stdev, tolerance = 1e-6)
    expect_gt(subspace_overlap(got$embeddings, ref$embeddings), 0.99)
})

test_that("getPhi requires its by = from grouping", {
    # sweep() needs constant STATS rows, which by = from guarantees
    set.seed(1)
    locs <- cbind(runif(6), runif(6))
    from <- c(1, 1, 2, 2, 3, 3)
    to   <- c(2, 3, 1, 3, 1, 2)
    # The sweep() warning is the mechanism under test
    flat <- suppressWarnings(Banksy:::getPhi(locs, from, to))
    grouped <- unlist(lapply(unique(from), function(g) {
        k <- from == g
        suppressWarnings(Banksy:::getPhi(locs, from[k], to[k]))
    }))
    expect_false(isTRUE(all.equal(as.vector(flat), as.vector(grouped))))
})

test_that("parallel group materialization returns identical CSC triplets", {
    skip_on_os("windows")                      # mclapply forks
    skip_if_not_installed("BPCells")
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    cid <- unname(split(seq_len(ncol(counts)), spe$cluster))

    # Must be an IterableMatrix, or this exercises the sequential fallback
    itm <- BPCells::write_matrix_memory(counts, compress = FALSE)
    expect_s4_class(itm, "IterableMatrix")

    seqk <- Banksy:::.materialize_groups(itm, cid, NULL, FALSE)
    par2 <- Banksy:::.materialize_groups(itm, cid, 2L, FALSE)

    expect_equal(length(par2), length(seqk))
    for (g in seq_along(seqk)) {
        expect_identical(par2[[g]]@i, seqk[[g]]@i, info = paste("group", g))
        expect_identical(par2[[g]]@p, seqk[[g]]@p, info = paste("group", g))
        expect_identical(par2[[g]]@x, seqk[[g]]@x, info = paste("group", g))
    }
})

test_that("num_cores is ignored for in-memory input", {
    # Pins the skip: in-memory input stays sequential whatever num_cores says.
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    cid <- unname(split(seq_len(ncol(counts)), spe$cluster))
    seqk <- Banksy:::.materialize_groups(counts, cid, NULL, FALSE)
    asked <- Banksy:::.materialize_groups(counts, cid, 4L, FALSE)
    for (g in seq_along(seqk))
        expect_identical(asked[[g]]@x, seqk[[g]]@x, info = paste("group", g))
    expect_message(Banksy:::.materialize_groups(counts, cid, 4L, TRUE),
                   "disk-backed input only")
})

test_that("num_cores does not change the lazy M=0 embedding", {
    skip_on_os("windows")
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    locs   <- Banksy:::getLocs(spe, NULL)
    cid    <- split(seq_len(ncol(counts)), spe$cluster)
    gknn   <- lapply(cid, function(ci) list(Banksy:::computeNeighbors(
        locs[ci, , drop = FALSE], spatial_mode = "kNN_median",
        k_geom = k_geom_group, verbose = FALSE, compute_phi = FALSE)))

    run <- function(nc) {
        op <- suppressMessages(Banksy:::.banksy_lazy_setup(
            counts, group_knn = gknn, group_idx = unname(cid),
            split_scale = TRUE, scale_max = 10, num_cores = nc,
            verbose = FALSE))
        suppressMessages(Banksy:::.banksy_lazy_solve(
            op, lambda = lambda, npcs = npcs, verbose = FALSE))
    }
    ref <- run(NULL); got <- run(2L)
    expect_equal(got$stdev, ref$stdev, tolerance = 1e-6)
    expect_gt(subspace_overlap(got$embeddings, ref$embeddings), 0.99)
})

test_that("num_cores = NULL keeps the sequential path", {
    # Guards the default: nothing forks unless asked.
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    cid <- unname(split(seq_len(ncol(counts)), spe$cluster))
    expect_silent(Banksy:::.materialize_groups(counts, cid, NULL, FALSE))
    expect_silent(Banksy:::.materialize_groups(counts, cid, 1L, FALSE))
})

test_that("runBanksyPCA accepts a BPCells-backed assay", {
    skip_if_not_installed("BPCells")
    counts <- as(SummarizedExperiment::assay(spe, "counts"), "dgCMatrix")
    bp <- spe
    SummarizedExperiment::assay(bp, "counts") <-
        BPCells::write_matrix_memory(counts, compress = FALSE)

    # Ungrouped and grouped, since only the grouped path was benchmarked
    e_ram <- reducedDim(lazy_pca(spe, k_geom = k_geom), pca_name)
    e_bp  <- reducedDim(lazy_pca(bp,  k_geom = k_geom), pca_name)
    expect_equal(dim(e_bp), dim(e_ram))
    expect_gt(subspace_overlap(e_ram, e_bp), 0.99)

    g_ram <- reducedDim(lazy_pca(spe, group = "cluster", split_scale = TRUE,
                                 k_geom = k_geom_group), pca_name)
    g_bp  <- reducedDim(lazy_pca(bp,  group = "cluster", split_scale = TRUE,
                                 k_geom = k_geom_group), pca_name)
    expect_gt(subspace_overlap(g_ram, g_bp), 0.99)
})

test_that("native Lanczos applies the requested scaling cap", {
    args <- list(se = spe, group = "cluster", k_geom = k_geom_group, device = "cpu")
    uncapped <- reducedDim(do.call(lazy_pca, args), pca_name)
    capped <- reducedDim(do.call(lazy_pca, c(args, list(scale_max = 2))), pca_name)
    gram <- reducedDim(do.call(lazy_pca, c(args, list(scale_max = 2,
                                                     pca_backend = "gram"))), pca_name)
    expect_gt(subspace_overlap(capped, gram), 0.999)
    expect_false(isTRUE(all.equal(uncapped, capped)))
})
