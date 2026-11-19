
# Lazy BANKSY operator for implicit PCA
#
# Computes PCA on the BANKSY matrix without materializing the full
# [2*n_genes x n_cells] product. The BanksyLazy operator implements
# implicit forward (A %*% x) and adjoint (t(A) %*% x) multiplications
# that irlba needs, operating directly on the sparse expression matrix
# and weight matrix.
#
# Ported from SeuratWrappers::RunBanksy lazy path.

# Validate npcs before the operator is built
.checkLazyNpcs <- function(npcs, n_genes, n_cells) {
    max_npcs <- min(2L * n_genes, n_cells) - 1L
    if (npcs >= max_npcs) {
        stop('npcs (', npcs, ') must be < min(2*n_genes, n_cells) = ',
             max_npcs + 1L)
    }
    if (min(2L * n_genes, n_cells) < 6L) {
        stop('lazy PCA requires at least 3 genes and 6 cells')
    }
    invisible(TRUE)
}

# Read disk-backed groups in batches to bound the fork results in flight.
.materialize_groups <- function(data_own, group_idx, num_cores, verbose) {
    one <- function(cid) as(data_own[, cid, drop = FALSE], 'dgCMatrix')
    nc <- if (is.null(num_cores)) 1L else as.integer(num_cores)
    if (is.na(nc) || nc < 1L) nc <- 1L
    if (nc == 1L || length(group_idx) <= 1L || .Platform$OS.type == 'windows')
        return(lapply(group_idx, one))

    if (!inherits(data_own, 'IterableMatrix')) {
        if (verbose) message('  Group materialization: sequential ',
                             '(num_cores applies to disk-backed input only)')
        return(lapply(group_idx, one))
    }

    if (verbose) message('  Parallel group materialization: ', nc, ' cores')
    out <- vector('list', length(group_idx))
    blocks <- split(seq_along(group_idx),
                    ceiling(seq_along(group_idx) / nc))
    for (b in blocks) {
        got <- parallel::mclapply(group_idx[b], one, mc.cores = nc)
        # mclapply returns try-error rather than stopping
        bad <- vapply(got, inherits, logical(1), 'try-error')
        if (any(bad))
            stop('per-group materialization failed in ', sum(bad),
                 ' of ', length(bad), ' groups in a block: ',
                 conditionMessage(attr(got[[which(bad)[1]]], 'condition')))
        out[b] <- got
        rm(got); gc(verbose = FALSE)
    }
    out
}

# Build the operator before applying the lambda weights.
.banksy_lazy_setup <- function(data_own,
                               knn_list = NULL,
                               group_knn = NULL,
                               group_idx = NULL,
                               split_scale = FALSE,
                               scale_max = 10,
                               num_cores = NULL,
                               verbose = TRUE) {

    n_genes <- nrow(data_own)
    n_cells <- ncol(data_own)
    gene_names <- rownames(data_own)
    cell_names <- colnames(data_own)
    has_groups <- !is.null(group_knn)

    if (has_groups) .checkGroupIdx(group_idx)

    if (has_groups) {
        # Per-group decomposition
        if (verbose) message('Building per-group weight matrices')
        W_list <- lapply(seq_along(group_idx), function(gr)
            .buildWeightMatrix(group_knn[[gr]][[1]],
                               length(group_idx[[gr]])))
        rm(group_knn); gc(verbose = FALSE)

        if (verbose) message('Building per-group expression matrices')

        # Materialize per-group dgCMatrix
        gcm_list <- .materialize_groups(data_own, group_idx, num_cores, verbose)

        own_result <- .lazy_own_scaling(NULL, split_scale, group_idx,
                                        groups = NULL, ugroups = NULL,
                                        n_genes, n_cells, scale_max, verbose,
                                        gcm_list = gcm_list)

        h0_result <- .lazy_h0_scaling_grouped(
            NULL, W_list, split_scale, group_idx,
            n_genes, n_cells, scale_max, verbose,
            gcm_list = gcm_list)

        if (verbose) {
            n_own_clip <- if (!is.null(own_result$excess)) length(own_result$excess@x) else 0
            n_h0_clip <- if (!is.null(h0_result$excess)) length(h0_result$excess@x) else 0
            message('Clipping corrections: own=', n_own_clip,
                    ' H0=', n_h0_clip, ' entries')
        }

        # Extract W CSC slots
        w_csc <- lapply(W_list, function(w)
            if (is(w, 'dgCMatrix')) w else as(w, 'dgCMatrix'))
        w_slots <- list(
            i = lapply(w_csc, slot, 'i'),
            p = lapply(w_csc, slot, 'p'),
            x = lapply(w_csc, slot, 'x'),
            ncol = vapply(w_csc, ncol, integer(1)))
        rm(w_csc)

        gcm_slots <- list(
            i = lapply(gcm_list, slot, 'i'),
            p = lapply(gcm_list, slot, 'p'),
            x = lapply(gcm_list, slot, 'x'))
        rm(gcm_list, data_own); gc(verbose = FALSE)

        banksy_op <- new('BanksyLazy', list(
            gcm_slots = gcm_slots,
            W_list = W_list, w_slots = w_slots,
            mu = list(own_result$mu, h0_result$mu),
            sd = list(own_result$sd, h0_result$sd),
            lam = NULL,
            excess = list(own_result$excess, h0_result$excess),
            sum_squares = c(own_result$sum_squares, h0_result$sum_squares),
            valid = list(own_result$valid, h0_result$valid),
            has_groups = TRUE,
            split_scale = split_scale,
            group_idx = group_idx,
            n_genes = n_genes, n_cells = n_cells,
            gene_names = gene_names, cell_names = cell_names
        ))
        rm(own_result, h0_result)
    } else {
        # Single-matrix path
        if (verbose) message('Building sparse weight matrix')
        W <- .buildWeightMatrix(knn_list[[1]], n_cells)
        rm(knn_list); gc(verbose = FALSE)

        own_result <- .lazy_own_scaling(data_own, split_scale, group_idx,
                                        groups = NULL, ugroups = NULL,
                                        n_genes, n_cells, scale_max, verbose)
        h0_result <- .lazy_h0_scaling(data_own, W, split_scale, group_idx,
                                      n_genes, n_cells, scale_max, verbose)

        if (verbose) {
            n_own_clip <- if (!is.null(own_result$excess)) length(own_result$excess@x) else 0
            n_h0_clip <- if (!is.null(h0_result$excess)) length(h0_result$excess@x) else 0
            message('Clipping corrections: own=', n_own_clip,
                    ' H0=', n_h0_clip, ' entries')
        }

        banksy_op <- new('BanksyLazy', list(
            gcm = data_own, W = W,
            mu = list(own_result$mu, h0_result$mu),
            sd = list(own_result$sd, h0_result$sd),
            lam = NULL,
            excess = list(own_result$excess, h0_result$excess),
            sum_squares = c(own_result$sum_squares, h0_result$sum_squares),
            valid = list(own_result$valid, h0_result$valid),
            has_groups = FALSE,
            split_scale = split_scale,
            group_idx = group_idx,
            n_genes = n_genes, n_cells = n_cells,
            gene_names = gene_names, cell_names = cell_names
        ))
        rm(own_result, h0_result)
    }

    # Reclaim memory before iterative solve
    gc(verbose = FALSE)

    banksy_op
}

# Solve for one lambda against an operator from .banksy_lazy_setup.
#
# @param banksy_op a BanksyLazy operator
# @param lambda numeric spatial weight in [0,1]
# @param npcs integer number of PCs to compute
# @param seed integer seed. NULL uses a fixed deterministic starting vector;
#   supplying a seed draws a random one instead, reproducibly
# @param pca_backend character "cpp" or "r"
# @param verbose logical
#
# @return list(embeddings, loadings, stdev, total_var)
.banksy_lazy_solve <- function(banksy_op,
                               lambda,
                               npcs = 50L,
                               seed = NULL,
                               pca_backend = c("cpp", "r"),
                               verbose = TRUE, device = NULL) {

    n_genes <- banksy_op$n_genes
    n_cells <- banksy_op$n_cells
    gene_names <- banksy_op$gene_names
    cell_names <- banksy_op$cell_names

    .checkLazyNpcs(npcs, n_genes, n_cells)

    # The one place lambda enters
    banksy_op$lam <- getLambdas(lambda, n_harmonics = 1)

    # SVD solve. Without a seed both backends start from a fixed vector, so the
    # Seed here, not in setup, so every lambda starts from the same vector
    verbose.seed(seed)
    pca_backend <- match.arg(pca_backend)
    if (!is.null(device)) banksy_gpu_status(reset = TRUE)
    if (pca_backend == "cpp" && !identical(device, "cpu")) {
        if (.banksy_sp_open(banksy_op, 1L, verbose)) {
            on.exit(.banksy_sp_close(), add = TRUE)
        } else if (identical(device, "cuda")) {
            stop("CUDA for the C++ backend is unavailable: ", banksy_gpu_status()$reason,
                 call. = FALSE)
        }
    }
    if (pca_backend == "cpp") {
        # irlba algorithm with C++ Q buffer management.
        # Ported from irlba::irlba R source. The implicit restart rotates
        # V via lanczos_extract (C++), avoiding the memory spike from
        # R's copy-on-modify on V %*% Bsvd$v.
        # Peak memory = Q (n_cells * work) + extraction buffer (n_cells * k).
        work <- as.integer(min(npcs + 7L, n_cells - 1L))
        maxit <- 1000L
        tol <- 1e-5
        svtol <- tol
        if (verbose) message('Computing BANKSY PCA (', npcs, ' PCs) via ',
                             'C++ irlba (work=', work, ')')

        m <- 2L * n_genes
        n <- n_cells
        k <- npcs
        eps <- .Machine$double.eps
        eps23 <- eps^(2/3)
        sqrteps <- sqrt(eps)

        # C++ managed V buffer (n x work) -- never copied by R
        V_buf <- numeric(as.double(n) * work)
        W_mat <- matrix(0.0, m, work)
        F_vec <- numeric(n)
        B <- NULL

        q1 <- .lazy_start_vector(n, seed = seed)
        lanczos_set_col(V_buf, 0L, q1, n)
        rm(q1)

        t0 <- proc.time()["elapsed"]
        mprod <- 0L
        iter <- 0L
        Smax <- 1.0
        Smin <- NULL
        lastsv <- numeric(0)
        converged <- FALSE
        restart <- FALSE

        while (iter < maxit) {
            iter <- iter + 1L
            j <- if (iter == 1L && !restart) 1L else k + 1L

            # -- Lanczos bidiagonalization: steps j..work --
            # First step of each cycle
            VJ <- lanczos_get_col(V_buf, j - 1L, n)
            avj <- as.numeric(.banksy_lazy_mult(
                banksy_op, matrix(VJ, ncol = 1)))
            rm(VJ)
            W_mat[, j] <- avj
            mprod <- mprod + 1L

            if (iter > 1L && j > 1L)
                W_mat[, j] <- W_mat[, j] - as.numeric(
                    W_mat[, 1:(j-1), drop=FALSE] %*%
                    crossprod(W_mat[, 1:(j-1), drop=FALSE], W_mat[, j]))

            S <- sqrt(sum(W_mat[, j]^2))
            if (S < eps23) {
                W_mat[, j] <- .lazy_start_vector(m, j + 1L, seed)
                if (j > 1L) W_mat[, j] <- W_mat[, j] - as.numeric(
                    W_mat[, 1:(j-1), drop=FALSE] %*%
                    crossprod(W_mat[, 1:(j-1), drop=FALSE], W_mat[, j]))
                W_mat[, j] <- W_mat[, j] / sqrt(sum(W_mat[, j]^2))
                S <- 0
            } else {
                W_mat[, j] <- W_mat[, j] / S
            }

            # Inner Lanczos loop
            while (j <= work) {
                # Adjoint
                F_vec <- as.numeric(.banksy_lazy_mult(
                    banksy_op, matrix(W_mat[, j], ncol = 1), transpose = TRUE))
                mprod <- mprod + 1L
                F_vec <- F_vec - S * lanczos_get_col(V_buf, j - 1L, n)
                F_vec <- lanczos_reorth(V_buf, j, F_vec, n)

                if (j + 1L <= work) {
                    R <- lanczos_norm(F_vec)
                    if (R < eps23) {
                        F_vec <- .lazy_start_vector(n, j + 1L, seed)
                        F_vec <- lanczos_reorth(V_buf, j, F_vec, n)
                        lanczos_set_col(V_buf, j,
                            F_vec / lanczos_norm(F_vec), n)
                        R <- 0
                    } else {
                        lanczos_set_col(V_buf, j, F_vec / R, n)
                    }

                    # Build B
                    if (is.null(B)) {
                        B <- matrix(c(S, R), nrow = 1)
                    } else {
                        B <- rbind(cbind(B, 0),
                                   c(rep(0, ncol(B) - 1), S, R))
                    }

                    # Forward for next step
                    VJP1 <- lanczos_get_col(V_buf, j, n)
                    W_mat[, j + 1L] <- as.numeric(.banksy_lazy_mult(
                        banksy_op, matrix(VJP1, ncol = 1)))
                    rm(VJP1)
                    mprod <- mprod + 1L
                    W_mat[, j + 1L] <- W_mat[, j + 1L] - R * W_mat[, j]
                    if (j > 1L)
                        W_mat[, j + 1L] <- W_mat[, j + 1L] - as.numeric(
                            W_mat[, 1:j, drop=FALSE] %*%
                            crossprod(W_mat[, 1:j, drop=FALSE], W_mat[, j + 1L]))
                    S <- sqrt(sum(W_mat[, j + 1L]^2))
                    if (S < eps23) {
                        W_mat[, j + 1L] <- .lazy_start_vector(m, j + 2L, seed)
                        if (j > 0L) W_mat[, j + 1L] <- W_mat[, j + 1L] - as.numeric(
                            W_mat[, 1:j, drop=FALSE] %*%
                            crossprod(W_mat[, 1:j, drop=FALSE], W_mat[, j + 1L]))
                        W_mat[, j + 1L] <- W_mat[, j + 1L] / sqrt(sum(W_mat[, j + 1L]^2))
                        S <- 0
                    } else {
                        W_mat[, j + 1L] <- W_mat[, j + 1L] / S
                    }
                } else {
                    B <- rbind(B, c(rep(0, j - 1), S))
                }
                j <- j + 1L
            }

            # -- Convergence test --
            Bsz <- nrow(B)
            R_F <- lanczos_norm(F_vec)
            F_vec <- F_vec / R_F
            Bsvd <- svd(B)
            Smax <- max(Smax, Bsvd$d[1])

            R_vals <- R_F * Bsvd$u[Bsz, , drop = FALSE]
            ct_conv <- all(abs(R_vals[1:k]) < tol * Smax)
            sv_conv <- length(lastsv) >= k &&
                all(abs(Bsvd$d[1:k] - lastsv[1:k]) < svtol * Bsvd$d[1:k])
            lastsv <- Bsvd$d

            if (verbose && (iter <= 2L || iter %% 5 == 0 || ct_conv || sv_conv)) {
                elapsed <- proc.time()["elapsed"] - t0
                message(sprintf(
                    "  iter=%d  mprod=%d  sv[%d]=%.4e  t=%.0fs",
                    iter, mprod, k, Bsvd$d[k], elapsed))
            }

            if (ct_conv || sv_conv) {
                converged <- TRUE
                if (verbose) message(sprintf(
                    "  Converged: iter=%d, mprod=%d", iter, mprod))
                break
            }

            # -- Implicit restart --
            V_rot <- lanczos_extract(V_buf, Bsvd$v[, 1:k, drop = FALSE],
                                     n, Bsz, k)
            for (i in seq_len(k))
                lanczos_set_col(V_buf, i - 1L, V_rot[, i], n)
            rm(V_rot)
            lanczos_set_col(V_buf, k, F_vec, n)

            B <- cbind(diag(Bsvd$d[1:k], nrow = k),
                       R_F * Bsvd$u[Bsz, 1:k])

            W_mat[, 1:k] <- W_mat[, 1:Bsz, drop = FALSE] %*%
                Bsvd$u[, 1:k, drop = FALSE]

            restart <- TRUE
        }

        if (!converged)
            warning("C++ irlba did not converge; try increasing maxit or work")

        # Final extraction (C++ managed, no spike)
        Bsvd <- svd(B)
        V <- lanczos_extract(V_buf, Bsvd$v[, 1:npcs, drop = FALSE],
                             n, nrow(B), npcs)
        rm(V_buf); gc(verbose = FALSE)

        U <- W_mat[, 1:nrow(B), drop = FALSE] %*%
             Bsvd$u[, 1:npcs, drop = FALSE]
        rm(W_mat)

        d <- Bsvd$d[1:npcs]
        rm(Bsvd, B, F_vec)
        pca <- list(u = U, v = V, d = d)

    } else {
        if (verbose) message('Computing BANKSY PCA (', npcs, ' PCs) via irlba')

        .lazy_mult_count$n <- 0L
        # fastpath is a C routine that needs a real matrix, and irlba only
        # skips it while mult is supplied. Dropping mult without this would
        # trade one failure for another.
        pca <- irlba::irlba(banksy_op, nv = npcs, fastpath = FALSE,
                            v = .lazy_start_vector(n_cells, seed = seed))
    }

    .lazy_assemble(pca$u, pca$v, pca$d, npcs, n_cells,
                   gene_names, cell_names, sum(banksy_op$lam^2 * banksy_op$sum_squares))
}

# Singular triplets to embeddings / loadings / stdev
.lazy_assemble <- function(U, V, d, npcs, n_cells, gene_names, cell_names, sum_squares) {
    # Cell embeddings: V * D
    embeddings <- sweep(V, 2, d, `*`)
    rownames(embeddings) <- cell_names
    colnames(embeddings) <- paste0('PC', seq_len(npcs))

    # Feature loadings
    loadings <- U
    feat_names <- c(gene_names, paste0(gene_names, '.m0'))
    rownames(loadings) <- feat_names
    colnames(loadings) <- paste0('PC', seq_len(npcs))

    list(embeddings = embeddings, loadings = loadings,
         stdev = d / sqrt(max(1, n_cells - 1)),
         total_var = sum_squares / (n_cells - 1))
}

# --- optional cuSPARSE backing for the lazy operator (cpp backend) ---------
# X and W stay resident on the device; only Lanczos vectors cross PCIe
#
# Declines to the CPU kernels when the operator will not fit on the device
.banksy_sp <- new.env(parent = emptyenv())
.banksy_sp$sym <- NULL
.banksy_sp$active <- FALSE
# ever_active and reason persist past .banksy_sp_close(), which clears active
.banksy_sp$ever_active <- FALSE
.banksy_sp$reason <- 'not attempted'

# Reset per measurement, so each run reports its own GPU status.
banksy_gpu_status <- function(reset = FALSE) {
    out <- list(used = isTRUE(.banksy_sp$ever_active), reason = .banksy_sp$reason)
    if (reset) { .banksy_sp$ever_active <- FALSE
                 .banksy_sp$reason <- 'not attempted' }
    out
}

.banksy_sp_open <- function(A, max_k = 1L, verbose = TRUE) {
    decline <- function(why) { .banksy_sp$reason <- why; FALSE }
    lib <- Sys.getenv('BANKSY_CUSPARSE_LIB', unset = '')
    if (!nzchar(lib)) return(decline('BANKSY_CUSPARSE_LIB unset'))
    if (!file.exists(lib)) return(decline('BANKSY_CUSPARSE_LIB does not exist'))
    if (!isTRUE(A$has_groups)) return(decline('operator has no groups'))
    if (is.null(A$gcm_slots) || is.null(A$w_slots))
        return(decline('operator slots not materialised'))

    # Decline before touching the host: the .C() call below re-materialises
    # the operator in host memory, so an oversized dataset OOMs instead of
    # falling back to CPU. Budget matches banksy_sp_init.
    nnz_x <- sum(vapply(A$gcm_slots$x, length, numeric(1)))
    nnz_w <- sum(vapply(A$w_slots$x, length, numeric(1)))
    ncol_tot <- sum(vapply(A$group_idx, length, numeric(1)))
    need <- nnz_x * 12 + nnz_w * 12 +            # (int32 index + double value)
            (ncol_tot + length(A$group_idx)) * 4 * 2 +   # xp / wp
            ncol_tot * 4 +                       # cid
            2 * A$n_cells * max_k * 8            # g_x, g_out
    cap <- as.numeric(Sys.getenv('BANKSY_CUSPARSE_HBM_GB', unset = '141')) * 1024^3
    if (need > cap)
        return(decline(sprintf('operator needs %.0f GB on device, cap %.0f GB',
                               need / 1024^3, cap / 1024^3)))

    # .C() rejects vectors longer than 2^31-1 and init passes unlist()ed
    # indices for every group. Binds well below the HBM ceiling.
    imax <- .Machine$integer.max
    if (nnz_x > imax || nnz_w > imax || ncol_tot > imax)
        return(decline(sprintf(
            'operator has %.2fe9 non-zeros; .C() caps vectors at %.2fe9 (~%.1fM cells)',
            max(nnz_x, nnz_w) / 1e9, imax / 1e9, imax / 195 / 1e6)))

    if (is.null(.banksy_sp$sym)) {
        info <- tryCatch(dyn.load(lib), error = function(e) NULL)
        if (is.null(info)) {
            warning('BANKSY_CUSPARSE_LIB set but could not be loaded; ',
                    'using CPU kernels', call. = FALSE)
            return(decline('library failed to dyn.load'))
        }
        .banksy_sp$sym <- lapply(
            c(init = 'banksy_sp_init', scaling = 'banksy_sp_scaling',
              fwd = 'banksy_sp_forward', adj = 'banksy_sp_adjoint',
              free = 'banksy_sp_free'),
            function(nm) getNativeSymbolInfo(nm, PACKAGE = info))
    }

    gs <- A$gcm_slots; ws <- A$w_slots
    ngr <- length(A$group_idx)
    n_g <- vapply(A$group_idx, length, integer(1))
    st <- .C(.banksy_sp$sym$init,
             as.integer(ngr), as.integer(A$n_genes), as.integer(A$n_cells),
             as.integer(max_k),
             as.integer(unlist(gs$i, use.names = FALSE)),
             as.integer(unlist(gs$p, use.names = FALSE)),
             as.double(unlist(gs$x, use.names = FALSE)),
             as.integer(unlist(ws$i, use.names = FALSE)),
             as.integer(unlist(ws$p, use.names = FALSE)),
             as.double(unlist(ws$x, use.names = FALSE)),
             as.integer(unlist(A$group_idx, use.names = FALSE)),
             as.integer(n_g),
             as.integer(vapply(gs$x, length, integer(1))),
             as.integer(vapply(ws$x, length, integer(1))))

    split <- isTRUE(A$split_scale)
    .C(.banksy_sp$sym$scaling, as.integer(split),
       as.double(if (split) A$mu[[1]] else 0),
       as.double(if (split) A$sd[[1]] else 1),
       as.double(if (split) A$mu[[2]] else 0),
       as.double(if (split) A$sd[[2]] else 1),
       as.integer(ngr))

    .banksy_sp$active <- TRUE
    .banksy_sp$ever_active <- TRUE
    .banksy_sp$reason <- 'active'
    if (verbose) message('  sparse matvecs on GPU (cuSPARSE, operator resident)')
    TRUE
}

.banksy_sp_close <- function() {
    if (isTRUE(.banksy_sp$active)) {
        .C(.banksy_sp$sym$free)
        .banksy_sp$active <- FALSE
    }
    invisible(NULL)
}

# BANKSY PCA as a BPCells transform chain, solved by BPCells::svds.
# Per-group scaling builds one chain per group and cbinds them, since
# add_rows/multiply_rows are row-wise.
#
# @param data_own IterableMatrix or dgCMatrix, genes x cells
# @param threads passed to BPCells::svds
#
# @return list(embeddings, loadings, stdev, total_var)
# clip(Z) == Z - E, with E sparse. Slice this group's columns out of the
# global excess matrix and wrap it for BPCells; NULL means nothing clipped.
.bpc_sub_excess <- function(z, excess, cid) {
    if (is.null(excess)) return(z)
    Eg <- excess[, cid, drop = FALSE]
    if (length(Eg@x) == 0L) return(z)
    z - BPCells::write_matrix_memory(as(Eg, 'dgCMatrix'), compress = FALSE)
}

.banksy_bpcells_pca <- function(data_own,
                                knn_list = NULL,
                                group_knn = NULL,
                                group_idx = NULL,
                                lambda,
                                npcs = 50L,
                                split_scale = FALSE,
                                scale_max = 10,
                                threads = 1L,
                                verbose = TRUE) {
    if (!requireNamespace('BPCells', quietly = TRUE))
        stop('pca_backend = "bpcells" requires the BPCells package')

    # Not min_scalar(): being elementwise it forces the dense XW product and
    # breaks X(Wv) associativity. Use clip(Z) == Z - E with E sparse, holding
    # z - scale_max on entries over the cap.

    n_genes <- nrow(data_own)
    n_cells <- ncol(data_own)
    gene_names <- rownames(data_own)
    cell_names <- colnames(data_own)
    .checkLazyNpcs(npcs, n_genes, n_cells)
    lam <- getLambdas(lambda, n_harmonics = 1)

    has_groups <- !is.null(group_knn)
    if (has_groups) .checkGroupIdx(group_idx)

    # add_rows() on a dgCMatrix returns a dense dgeMatrix, so in-memory input
    # must be wrapped. Uncompressed: the solver re-reads once per Lanczos
    # pass and decompression is single-threaded.
    # Disk-backed input is left alone.
    if (!inherits(data_own, 'IterableMatrix')) {
        if (verbose) message('Wrapping input as an in-memory IterableMatrix')
        data_own <- BPCells::write_matrix_memory(data_own, compress = FALSE)
    }

    gidx <- if (has_groups) group_idx else list(seq_len(n_cells))
    n_groups <- length(gidx)

    if (verbose) message('Building BANKSY matrix as a BPCells chain (',
                         n_groups, ' group(s))')

    # Sample sd, matching scaler() / FastRowScale: n/(n-1) correction.
    row_stat <- function(mat, what) {
        v <- BPCells::matrix_stats(mat, row_stats = what)$row_stats
        as.numeric(v[what, ])
    }
    row_scale <- function(mat) {
        mu <- row_stat(mat, 'mean')
        sd <- sqrt(pmax(row_stat(mat, 'variance'), 0))
        zero <- sd == 0
        sd[zero] <- 1
        list(mu = mu, sd = sd,
             sum_squares = .lazy_scaled_ss(zero, ncol(mat), NULL))
    }

    # Per-group W, built once: needed both for the global statistics below
    # and for each group's chain.
    Wl <- lapply(seq_len(n_groups), function(gr)
        if (has_groups) .buildWeightMatrix(group_knn[[gr]][[1]],
                                           length(gidx[[gr]]))
        else .buildWeightMatrix(knn_list[[1]], n_cells))

    # Without split_scale the scaling parameters are global, so they are
    # computed once over the whole matrix rather than per group. The H0 stats
    # need XW over all cells, which is the block-diagonal assembly of the
    # per-group products.
    glob <- NULL
    if (!split_scale && n_groups > 1L) {
        XWall <- do.call(cbind, lapply(seq_len(n_groups), function(gr)
            data_own[, gidx[[gr]], drop = FALSE] %*% Wl[[gr]]))
        glob <- list(own = row_scale(data_own), h0 = row_scale(XWall))
        rm(XWall)
    }

    # The excess matrices come from the existing streaming kernels, which
    # compute them per group without ever materialising XW.
    exc <- list(NULL, NULL)
    if (is.finite(scale_max)) {
        op <- .banksy_lazy_setup(
            data_own, knn_list = knn_list, group_knn = group_knn,
            group_idx = group_idx, split_scale = split_scale,
            scale_max = scale_max, verbose = FALSE)
        exc <- op$excess
        rm(op); gc(verbose = FALSE)
    }

    sum_squares <- if (is.null(glob)) c(0, 0) else
        c(glob$own$sum_squares, glob$h0$sum_squares)
    blocks <- vector('list', n_groups)
    for (gr in seq_len(n_groups)) {
        cid <- gidx[[gr]]
        Xg <- if (has_groups) data_own[, cid, drop = FALSE] else data_own
        XWg <- Xg %*% Wl[[gr]]

        if (is.null(glob)) {
            own <- row_scale(Xg)
            h0 <- row_scale(XWg)
            sum_squares <- sum_squares + c(own$sum_squares, h0$sum_squares)
        } else {
            own <- glob$own
            h0 <- glob$h0
        }

        zo <- BPCells::multiply_rows(BPCells::add_rows(Xg, -own$mu), 1 / own$sd)
        zh <- BPCells::multiply_rows(BPCells::add_rows(XWg, -h0$mu), 1 / h0$sd)
        if (is.finite(scale_max)) {
            zo <- .bpc_sub_excess(zo, exc[[1]], cid)
            zh <- .bpc_sub_excess(zh, exc[[2]], cid)
        }
        blocks[[gr]] <- rbind(zo * lam[1], zh * lam[2])
        if (verbose && (n_groups < 10 || gr %% 50 == 0 || gr == n_groups))
            message('  chain: group ', gr, ' / ', n_groups)
    }

    M <- if (n_groups == 1L) blocks[[1]] else do.call(cbind, blocks)
    rm(blocks)

    if (verbose) message('Solving via BPCells::svds (k=', npcs,
                         ', threads=', threads, ')')
    s <- BPCells::svds(M, k = npcs, threads = threads)

    # cbind-ing per group puts cells in group order; restore the original
    # column order before returning.
    V <- s$v
    if (has_groups) {
        ord <- unlist(gidx, use.names = FALSE)
        Vo <- matrix(0, n_cells, npcs)
        Vo[ord, ] <- V
        V <- Vo
    }

    sum_squares <- sum_squares - vapply(exc, .lazy_clip_ss, numeric(1), scale_max)
    .lazy_assemble(s$u, V, s$d, npcs, n_cells, gene_names, cell_names,
                   sum(lam^2 * sum_squares))
}

# Single-shot lazy PCA: setup then one solve. Called by
# SeuratWrappers::RunBanksy via ':::'. For several lambdas use
# .banksy_lazy_setup once and .banksy_lazy_solve per value.
#
# @inheritParams .banksy_lazy_setup
# @param lambda numeric spatial weight in [0,1]
# @param npcs integer number of PCs to compute
# @param seed integer seed, as in .banksy_lazy_solve
# @param pca_backend character "cpp" or "r"
#
# @return list(embeddings, loadings, stdev, total_var)
.banksy_lazy_pca_core <- function(data_own,
                                   knn_list = NULL,
                                   group_knn = NULL,
                                   group_idx = NULL,
                                   lambda,
                                   npcs = 50L,
                                   split_scale = FALSE,
                                   scale_max = 10,
                                   seed = NULL,
                                   pca_backend = c("cpp", "r", "bpcells"),
                                   num_cores = NULL,
                                   verbose = TRUE, device = NULL) {

    pca_backend <- match.arg(pca_backend, c("cpp", "r", "bpcells"))
    # bpcells never builds the operator, so dispatch before setup
    if (pca_backend == "bpcells")
        return(.banksy_bpcells_pca(
            data_own, knn_list = knn_list, group_knn = group_knn,
            group_idx = group_idx, lambda = lambda, npcs = npcs,
            split_scale = split_scale, scale_max = scale_max,
            threads = as.integer(Sys.getenv("BANKSY_SVDS_THREADS", "1")),
            verbose = verbose))

    # Before the build, so an impossible npcs fails as fast as it used to
    .checkLazyNpcs(npcs, nrow(data_own), ncol(data_own))

    banksy_op <- .banksy_lazy_setup(
        data_own, knn_list = knn_list, group_knn = group_knn,
        group_idx = group_idx, split_scale = split_scale,
        scale_max = scale_max, num_cores = num_cores, verbose = verbose)

    .banksy_lazy_solve(banksy_op, lambda = lambda, npcs = npcs, seed = seed,
                       pca_backend = pca_backend, verbose = verbose, device = device)
}

# Reject empty groups: the C++ scaling kernels divide by group size, so a
# zero-sized group yields Inf and propagates NaNs. Arises when the grouping
# variable has NA, since unique() keeps NA but no cell matches it.
.checkGroupIdx <- function(group_idx) {
    empty <- which(lengths(group_idx) == 0L)
    if (length(empty) > 0L) {
        stop('group(s) with no cells: ', paste(empty, collapse = ', '),
             '. Check the grouping variable for NA values')
    }
}

# Each nonconstant feature contributes one unit of sample variance per group.
.lazy_scaled_ss <- function(zero, n_cells, group_idx) {
    if (is.matrix(zero))
        sum((nrow(zero) - colSums(zero)) * (lengths(group_idx) - 1))
    else
        (length(zero) - sum(zero)) * (as.double(n_cells) - 1)
}

# Clipping a z-score from cap + excess to cap removes this sum of squares.
.lazy_clip_ss <- function(excess, scale_max) {
    if (is.null(excess)) return(0)
    x <- excess@x
    2 * scale_max * sum(x) + as.numeric(crossprod(x))
}

# Own expression scaling params + clipping excess
.lazy_own_scaling <- function(data_own, split_scale, group_idx, groups,
                              ugroups, n_genes, n_cells, scale_max, verbose,
                              gcm_list = NULL) {
    if (verbose) message('Computing scaling parameters for own expression')

    if (split_scale) {
        mu <- matrix(0, nrow = n_genes, ncol = length(group_idx))
        sd <- matrix(0, nrow = n_genes, ncol = length(group_idx))
        for (gr in seq_along(group_idx)) {
            grp <- if (!is.null(gcm_list)) gcm_list[[gr]]
                   else data_own[, group_idx[[gr]], drop = FALSE]
            n_c <- as.double(ncol(grp))
            mu[, gr] <- Matrix::rowMeans(grp)
            sd[, gr] <- sqrt(pmax(
                n_c / (n_c - 1) * (Matrix::rowMeans(grp^2) - mu[, gr]^2), 0
            ))
        }
        # No cross-group valid mask: per-group centering already yields a 0
        # contribution for a gene in groups where it is constant, while keeping
        # its z-scored signal where it varies (matches the non-lazy scaler).
        valid <- NULL
    } else {
        if (!is.null(gcm_list)) {
            # Aggregate global stats from per-group data
            row_sums <- numeric(n_genes)
            row_sq_sums <- numeric(n_genes)
            for (gr in seq_along(gcm_list)) {
                row_sums <- row_sums + Matrix::rowSums(gcm_list[[gr]])
                row_sq_sums <- row_sq_sums + Matrix::rowSums(gcm_list[[gr]]^2)
            }
            n_c <- as.double(n_cells)
            mu <- row_sums / n_c
            sd <- sqrt(pmax(n_c / (n_c - 1) * (row_sq_sums / n_c - mu^2), 0))
        } else {
            n_c <- as.double(n_cells)
            # MatrixGenerics dispatches for base matrix, dgCMatrix and
            # on-disk backends alike; base::rowMeans needs a real dim() and
            # fails on BPCells (issue #79).
            mu <- MatrixGenerics::rowMeans(data_own)
            sd <- sqrt(pmax(
                n_c / (n_c - 1) *
                    (MatrixGenerics::rowMeans(data_own^2) - mu^2), 0
            ))
        }
        valid <- NULL
    }

    zero <- sd == 0
    sum_squares <- .lazy_scaled_ss(zero, n_cells, group_idx)
    sd[zero] <- 1
    rm(zero)

    # Compute clipping excess via C++ (no R temporaries)
    if (verbose) message('Computing clipping excess for own expression')
    if (!is.null(gcm_list)) {
        mu_mat <- if (is.matrix(mu)) mu else matrix(0, 0, 0)
        sd_mat <- if (is.matrix(sd)) sd else matrix(0, 0, 0)
        mu_vec <- if (!is.matrix(mu)) mu else numeric(0)
        sd_vec <- if (!is.matrix(sd)) sd else numeric(0)
        exc <- own_excess_cpp(
            lapply(gcm_list, slot, 'i'), lapply(gcm_list, slot, 'p'),
            lapply(gcm_list, slot, 'x'), group_idx,
            split_scale, mu_mat, sd_mat, mu_vec, sd_vec,
            valid, scale_max, n_genes, n_cells)
        excess <- if (length(exc$i) > 0L)
            Matrix::sparseMatrix(i = exc$i, j = exc$j, x = exc$x,
                                 dims = c(n_genes, n_cells))
        else NULL
    } else {
        excess <- .lazy_own_excess(data_own, mu, sd, valid, split_scale,
                                   group_idx, groups, ugroups,
                                   n_genes, n_cells, scale_max)
    }

    list(mu = mu, sd = sd, valid = valid, excess = excess,
         sum_squares = sum_squares - .lazy_clip_ss(excess, scale_max))
}

.lazy_own_excess <- function(data_own, mu, sd, valid, split_scale, group_idx,
                             groups, ugroups, n_genes, n_cells, scale_max,
                             gcm_list = NULL) {
    if (!is.null(gcm_list)) {
        # Per-group excess from materialized dgCMatrix list
        exc_i <- integer(0); exc_j <- integer(0); exc_x <- numeric(0)
        for (gr in seq_along(gcm_list)) {
            g <- gcm_list[[gr]]
            cid <- group_idx[[gr]]
            gi <- g@i + 1L
            gj <- rep(cid, diff(g@p))
            if (split_scale) {
                g_mu <- mu[cbind(gi, gr)]
                g_sd <- sd[cbind(gi, gr)]
            } else {
                g_mu <- mu[gi]
                g_sd <- sd[gi]
            }
            exceed <- g@x > g_mu + scale_max * g_sd
            if (split_scale && !is.null(valid)) exceed <- exceed & valid[gi]
            if (any(exceed)) {
                z_vals <- (g@x[exceed] - g_mu[exceed]) / g_sd[exceed]
                exc_i <- c(exc_i, gi[exceed])
                exc_j <- c(exc_j, gj[exceed])
                exc_x <- c(exc_x, z_vals - scale_max)
            }
        }
        if (length(exc_i) > 0)
            return(Matrix::sparseMatrix(i = exc_i, j = exc_j, x = exc_x,
                                        dims = c(n_genes, n_cells)))
        else
            return(NULL)
    }
    # On-disk backends have no @i/@p/@x, and the dense arithmetic below
    # returns lazy S4 transforms that any() and Matrix() cannot consume.
    # Stream in column chunks, reusing the sparse path per chunk (issue #79).
    if (!inherits(data_own, 'sparseMatrix') && !is.matrix(data_own)) {
        # With groups = NULL, match() returns integer(0), cbind() drops the
        # column, and mu[cbind(ci, cgr)] degrades to linear indexing: wrong
        # numbers, no error. Both callers pass groups whenever split_scale.
        if (split_scale && (is.null(groups) || is.null(ugroups))) {
            stop('split_scale = TRUE requires groups and ugroups for ',
                 'streamed (non-sparse) input')
        }
        # Nothing can exceed an infinite cap, so skip the sweep entirely
        if (!is.finite(scale_max)) return(NULL)
        chunk_sz <- max(1L, min(n_cells, as.integer(2e7 %/% max(1L, n_genes))))
        exc_i <- integer(0); exc_j <- integer(0); exc_x <- numeric(0)
        for (start in seq(1L, n_cells, by = chunk_sz)) {
            cid <- seq(start, min(start + chunk_sz - 1L, n_cells))
            ch <- as(data_own[, cid, drop = FALSE], 'dgCMatrix')
            ci <- ch@i + 1L
            cj <- rep(cid, diff(ch@p))
            if (split_scale) {
                cgr <- match(groups[cj], ugroups)
                c_mu <- mu[cbind(ci, cgr)]
                c_sd <- sd[cbind(ci, cgr)]
            } else {
                c_mu <- mu[ci]
                c_sd <- sd[ci]
            }
            exceed <- ch@x > c_mu + scale_max * c_sd
            if (split_scale && !is.null(valid)) exceed <- exceed & valid[ci]
            if (any(exceed)) {
                exc_i <- c(exc_i, ci[exceed])
                exc_j <- c(exc_j, cj[exceed])
                exc_x <- c(exc_x,
                           (ch@x[exceed] - c_mu[exceed]) / c_sd[exceed] -
                               scale_max)
            }
        }
        if (length(exc_i) == 0L) return(NULL)
        return(Matrix::sparseMatrix(i = exc_i, j = exc_j, x = exc_x,
                                    dims = c(n_genes, n_cells)))
    }
    if (inherits(data_own, 'sparseMatrix')) {
        own_i <- data_own@i + 1L
        own_j <- rep(seq_len(n_cells), diff(data_own@p))
        if (split_scale) {
            own_gr <- match(groups[own_j], ugroups)
            own_mu <- mu[cbind(own_i, own_gr)]
            own_sd <- sd[cbind(own_i, own_gr)]
        } else {
            own_mu <- mu[own_i]
            own_sd <- sd[own_i]
        }
        exceed <- data_own@x > own_mu + scale_max * own_sd
        if (split_scale && !is.null(valid)) exceed <- exceed & valid[own_i]
        if (any(exceed)) {
            ei <- own_i[exceed]
            z_vals <- (data_own@x[exceed] - own_mu[exceed]) / own_sd[exceed]
            Matrix::sparseMatrix(
                i = ei, j = own_j[exceed],
                x = z_vals - scale_max,
                dims = c(n_genes, n_cells))
        } else {
            NULL
        }
    } else {
        if (split_scale) {
            excess <- Matrix::sparseMatrix(
                i = integer(0), j = integer(0),
                dims = c(n_genes, n_cells))
            for (gr in seq_along(group_idx)) {
                cid <- group_idx[[gr]]
                z_own <- (data_own[, cid, drop = FALSE] - mu[, gr]) / sd[, gr]
                z_own[!valid, ] <- 0
                exceed_mask <- z_own > scale_max
                if (any(exceed_mask)) {
                    excess[, cid] <- Matrix::Matrix(
                        (z_own - scale_max) * exceed_mask, sparse = TRUE)
                }
            }
            if (length(excess@x) == 0) NULL else excess
        } else {
            z_own <- (data_own - mu) / sd
            exceed_mask <- z_own > scale_max
            if (any(exceed_mask)) {
                Matrix::Matrix((z_own - scale_max) * exceed_mask, sparse = TRUE)
            } else {
                NULL
            }
        }
    }
}

# H0 scaling params + two-pass clipping excess
.lazy_h0_scaling <- function(data_own, W, split_scale, group_idx,
                             n_genes, n_cells, scale_max, verbose) {
    if (verbose) message('Computing scaling params and clipping for H0')
    chunk_sz <- 100L

    # Pass 1: compute mu, ss, and per-gene max of H0 = data_own %*% W
    if (split_scale) {
        n_groups <- length(group_idx)
        mu <- matrix(0, nrow = n_genes, ncol = n_groups)
        ss <- matrix(0, nrow = n_genes, ncol = n_groups)
        max_h0 <- matrix(-Inf, nrow = n_genes, ncol = n_groups)
        for (ch_start in seq(1L, n_genes, by = chunk_sz)) {
            ch_end <- min(ch_start + chunk_sz - 1L, n_genes)
            ri <- ch_start:ch_end
            chunk <- as.matrix(data_own[ri, , drop = FALSE] %*% W)
            for (gr in seq_along(group_idx)) {
                cid <- group_idx[[gr]]
                chunk_group <- chunk[, cid, drop = FALSE]
                mu[ri, gr] <- rowMeans(chunk_group)
                ss[ri, gr] <- rowSums(chunk_group * chunk_group)
                max_h0[ri, gr] <- apply(chunk_group, 1, max)
            }
        }
        sd <- matrix(0, nrow = n_genes, ncol = n_groups)
        for (gr in seq_along(group_idx)) {
            n_c <- as.double(length(group_idx[[gr]]))
            sd[, gr] <- sqrt(pmax(
                n_c / (n_c - 1) * (ss[, gr] / n_c - mu[, gr]^2), 0
            ))
        }
        valid <- NULL
    } else {
        mu <- numeric(n_genes)
        ss <- numeric(n_genes)
        max_h0 <- rep(-Inf, n_genes)
        for (ch_start in seq(1L, n_genes, by = chunk_sz)) {
            ch_end <- min(ch_start + chunk_sz - 1L, n_genes)
            ri <- ch_start:ch_end
            chunk <- as.matrix(data_own[ri, , drop = FALSE] %*% W)
            mu[ri] <- rowMeans(chunk)
            ss[ri] <- rowSums(chunk * chunk)
            max_h0[ri] <- apply(chunk, 1, max)
        }
        n_c <- as.double(n_cells)
        sd <- sqrt(pmax(n_c / (n_c - 1) * (ss / n_c - mu * mu), 0))
        valid <- NULL
    }

    zero <- sd == 0
    sum_squares <- .lazy_scaled_ss(zero, n_cells, group_idx)
    sd[zero] <- 1
    rm(zero)
    thresh <- mu + scale_max * sd

    # Identify genes that need clipping
    if (split_scale) {
        clip_genes <- which(rowSums(max_h0 > thresh) > 0)
    } else {
        clip_genes <- which(max_h0 > thresh)
    }
    if (verbose) message('H0 genes requiring clipping: ', length(clip_genes),
                         ' / ', n_genes)

    # Pass 2: compute excess for clipped genes only
    excess <- .lazy_h0_excess(data_own, W, mu, sd, split_scale, group_idx,
                              clip_genes, chunk_sz, n_genes, n_cells, scale_max)

    list(mu = mu, sd = sd, valid = valid, excess = excess,
         sum_squares = sum_squares - .lazy_clip_ss(excess, scale_max))
}

.lazy_h0_excess <- function(data_own, W, mu, sd, split_scale, group_idx,
                            clip_genes, chunk_sz, n_genes, n_cells, scale_max) {
    if (length(clip_genes) == 0) return(NULL)

    exc_cap <- max(1024L, length(clip_genes) * 10L)
    exc_i <- integer(exc_cap)
    exc_j <- integer(exc_cap)
    exc_x <- numeric(exc_cap)
    exc_n <- 0L

    clip_chunks <- unique((clip_genes - 1L) %/% chunk_sz)
    for (ch_idx in clip_chunks) {
        ch_start <- ch_idx * chunk_sz + 1L
        ch_end <- min(ch_start + chunk_sz - 1L, n_genes)
        ri <- ch_start:ch_end
        ri_clip <- ri[ri %in% clip_genes]
        chunk <- as.matrix(data_own[ri_clip, , drop = FALSE] %*% W)
        scan_idx <- if (split_scale) group_idx else list(seq_len(n_cells))
        for (gr in seq_along(scan_idx)) {
            cid <- scan_idx[[gr]]
            if (split_scale) {
                z_chunk <- (chunk[, cid, drop = FALSE] -
                    mu[ri_clip, gr]) / sd[ri_clip, gr]
            } else {
                z_chunk <- (chunk - mu[ri_clip]) / sd[ri_clip]
            }
            wh <- which(z_chunk > scale_max, arr.ind = TRUE)
            if (nrow(wh) > 0) {
                new_n <- nrow(wh)
                while (exc_n + new_n > length(exc_i)) {
                    exc_cap <- exc_cap * 2L
                    length(exc_i) <- exc_cap
                    length(exc_j) <- exc_cap
                    length(exc_x) <- exc_cap
                }
                idx <- seq(exc_n + 1L, exc_n + new_n)
                exc_i[idx] <- ri_clip[wh[, 1]]
                exc_j[idx] <- cid[wh[, 2]]
                exc_x[idx] <- z_chunk[wh] - scale_max
                exc_n <- exc_n + new_n
            }
        }
    }

    if (exc_n == 0L) return(NULL)
    Matrix::sparseMatrix(
        i = exc_i[1:exc_n], j = exc_j[1:exc_n],
        x = exc_x[1:exc_n], dims = c(n_genes, n_cells))
}

# Per-group H0 scaling via C++ column-wise sweep (no intermediate allocation)
.lazy_h0_scaling_grouped <- function(data_own, W_list, split_scale, group_idx,
                                     n_genes, n_cells, scale_max, verbose,
                                     gcm_list = NULL) {
    if (verbose) message('Computing scaling params and clipping for H0 (per-group)')
    n_groups <- length(group_idx)

    # Extract gcm CSC slots (always per-group)
    gcm_i <- lapply(gcm_list, slot, 'i')
    gcm_p <- lapply(gcm_list, slot, 'p')
    gcm_x <- lapply(gcm_list, slot, 'x')

    # Extract W CSC slots
    w_csc <- lapply(W_list, function(w)
        if (is(w, 'dgCMatrix')) w else as(w, 'dgCMatrix'))
    w_i <- lapply(w_csc, slot, 'i')
    w_p <- lapply(w_csc, slot, 'p')
    w_x <- lapply(w_csc, slot, 'x')
    rm(w_csc)

    if (verbose) {
        for (gr in seq_along(group_idx))
            message('  Group ', gr, ': ', length(group_idx[[gr]]), ' cells')
    }

    # Pass 1: per-group stats via C++
    stats <- h0_group_stats_cpp(
        gcm_i, gcm_p, gcm_x, nrow(gcm_list[[1]]),
        w_i, w_p, w_x, group_idx)

    mu_g <- stats$mu
    ss_g <- stats$ss
    max_g <- stats$max_val
    rm(stats)

    # Derive mu, sd, valid
    if (split_scale) {
        mu <- mu_g
        sd <- matrix(0, nrow = n_genes, ncol = n_groups)
        for (gr in seq_along(group_idx)) {
            n_c <- as.double(length(group_idx[[gr]]))
            sd[, gr] <- sqrt(pmax(
                n_c / (n_c - 1) * (ss_g[, gr] / n_c - mu[, gr]^2), 0
            ))
        }
        valid <- NULL
    } else {
        n_g_vec <- vapply(group_idx, length, integer(1))
        mu <- rowSums(sweep(mu_g, 2, n_g_vec, `*`)) / n_cells
        ss <- rowSums(ss_g)
        n_c <- as.double(n_cells)
        sd <- sqrt(pmax(n_c / (n_c - 1) * (ss / n_c - mu * mu), 0))
        valid <- NULL
    }

    zero <- sd == 0
    sum_squares <- .lazy_scaled_ss(zero, n_cells, group_idx)
    sd[zero] <- 1
    rm(zero)
    thresh <- mu + scale_max * sd

    # Identify clip genes
    if (split_scale) {
        clip_genes <- which(rowSums(max_g > thresh) > 0)
    } else {
        max_h0 <- apply(max_g, 1, max)
        clip_genes <- which(max_h0 > thresh)
    }
    rm(mu_g, ss_g, max_g)
    if (verbose) message('H0 genes requiring clipping: ', length(clip_genes),
                         ' / ', n_genes)

    # Pass 2: excess via C++ (only for clip genes, no dense intermediates)
    if (length(clip_genes) == 0) {
        excess <- NULL
    } else {
        mu_mat <- if (is.matrix(mu)) mu else matrix(mu, ncol = 1)
        sd_mat <- if (is.matrix(sd)) sd else matrix(sd, ncol = 1)
        exc <- h0_group_excess_cpp(
            gcm_i, gcm_p, gcm_x, nrow(gcm_list[[1]]),
            w_i, w_p, w_x, group_idx,
            as.integer(clip_genes), split_scale, mu_mat, sd_mat, scale_max)
        excess <- if (length(exc$i) > 0L)
            Matrix::sparseMatrix(i = exc$i, j = exc$j, x = exc$x,
                                 dims = c(n_genes, n_cells))
        else NULL
    }

    list(mu = mu, sd = sd, valid = valid, excess = excess,
         sum_squares = sum_squares - .lazy_clip_ss(excess, scale_max))
}

# The operator, as a class irlba can multiply.
#
# irlba's mult argument is deprecated and will be removed; its replacement is
# a matrix class carrying its own %*%. S4 is required, not S3 with
# setOldClass: %*% is a primitive whose S4 dispatch only fires when isS4() is
# TRUE, so an S3 list reaches base %*% and errors with "requires
# numeric/complex matrix/vector arguments" regardless of any method
# registered against it.
#
# contains = 'list' keeps every A$field access in this file working unchanged.
#' Lazy BANKSY operator
#'
#' The operator represents the BANKSY matrix without storing it in full.
#'
#' @param x A lazy BANKSY operator or a matrix.
#' @param y A matrix if \code{x} is a lazy operator, or a lazy operator otherwise.
#' @return \code{dim()} returns the feature and cell counts.
#'   Matrix multiplication returns the product.
#' @keywords internal
#' @importFrom methods setClass setMethod signature new as is slot
#' @importFrom stats rnorm
#' @exportClass BanksyLazy
methods::setClass("BanksyLazy", contains = "list")

#' @rdname BanksyLazy-class
#' @exportMethod dim
methods::setMethod("dim", "BanksyLazy",
                   function(x) c(x$n_genes * 2L, x$n_cells))

# irlba grows its Krylov basis across iterations and never collects; without
# this the r backend's peak climbs with the iteration count. Carried over from
# the mult hook these methods replace. Only the r backend reaches here -- the
# cpp solver calls .banksy_lazy_mult directly and manages its own buffers.
.lazy_mult_count <- new.env(parent = emptyenv())
.lazy_mult_count$n <- 0L

.banksy_lazy_mult_gc <- function(A, x) {
    .lazy_mult_count$n <- .lazy_mult_count$n + 1L
    if (.lazy_mult_count$n %% 20L == 0L) gc(verbose = FALSE)
    .banksy_lazy_mult(A, x)
}

# Both argument orders: irlba calls mult(A, V) and mult(V, A). Each defers to
# .banksy_lazy_mult, which reads the operand order itself and sets the adjoint
# flag -- the same call the mult hook made.
#' @exportMethod %*%
#' @rdname BanksyLazy-class
methods::setMethod("%*%", methods::signature(x = "BanksyLazy", y = "ANY"),
                   function(x, y) .banksy_lazy_mult_gc(x, y))

#' @exportMethod %*%
#' @rdname BanksyLazy-class
methods::setMethod("%*%", methods::signature(x = "ANY", y = "BanksyLazy"),
                   function(x, y) .banksy_lazy_mult_gc(x, y))

# Starting vector for the iterative solvers. With seed = NULL this is a fixed
# vector, so the lazy path is reproducible without touching the caller's RNG:
# sin() of an integer sequence is dense and aperiodic, hence not orthogonal to
# the leading singular subspace. A seed instead draws a random start, which
# lets callers vary it reproducibly. `k` varies the phase so each breakdown
# restart gets a distinct vector.
.lazy_start_vector <- function(n, k = 1L, seed = NULL) {
    v <- if (is.null(seed)) sin(seq_len(n) * k) else rnorm(n)
    v / sqrt(sum(v^2))
}

.as_base <- function(x) {
    if (inherits(x, 'Matrix')) x <- as.matrix(x)
    if (!is.matrix(x)) x <- as.matrix(x)
    storage.mode(x) <- 'double'
    x
}

# t(m) %*% x. On-disk backends implement %*% and a lazy t() but not
# crossprod(); dgCMatrix keeps the faster crossprod path (issue #79).
.crossmul <- function(m, x) {
    if (inherits(m, 'sparseMatrix') || is.matrix(m)) crossprod(m, x)
    else Matrix::t(m) %*% x
}

# --- Lazy operator dispatch ---

.banksy_lazy_mult <- function(A, x, transpose = FALSE) {
    if (inherits(x, 'BanksyLazy')) {
        tmp <- A; A <- x; x <- tmp; transpose <- TRUE
    }
    x <- .as_base(x)
    k <- ncol(x)
    if (!transpose) .banksy_forward(A, x, k)
    else .banksy_adjoint(A, x, k)
}

.banksy_forward <- function(A, x, k) {
    if (isTRUE(.banksy_sp$active)) {
        ng <- A$n_genes
        raw <- matrix(.C(.banksy_sp$sym$fwd, as.double(x), as.integer(k),
                         out = double(2 * ng * k))$out, 2 * ng, k)
        own <- raw[seq_len(ng), , drop = FALSE]
        h0 <- raw[ng + seq_len(ng), , drop = FALSE]
        if (!A$split_scale) {
            cs <- colSums(x)
            own <- (own - outer(A$mu[[1]], cs)) / A$sd[[1]]
            h0 <- (h0 - outer(A$mu[[2]], cs)) / A$sd[[2]]
        }
        own <- A$lam[1] * own; h0 <- A$lam[2] * h0
        if (!is.null(A$excess[[1]]))
            own <- own - A$lam[1] * .as_base(A$excess[[1]] %*% x)
        if (!is.null(A$excess[[2]]))
            h0 <- h0 - A$lam[2] * .as_base(A$excess[[2]] %*% x)
        return(rbind(own, h0))
    }
    if (isTRUE(A$has_groups)) {
        ws <- A$w_slots
        gs_i <- A$gcm_slots$i
        gs_p <- A$gcm_slots$p
        gs_x <- A$gcm_slots$x

        if (A$split_scale) {
            result <- banksy_forward_cpp(
                gs_i, gs_p, gs_x, A$n_genes, A$n_cells,
                ws$i, ws$p, ws$x, ws$ncol,
                A$group_idx, x,
                TRUE, A$mu[[1]], A$sd[[1]], A$mu[[2]], A$sd[[2]],
                A$lam, A$valid[[1]], A$valid[[2]])

            if (!is.null(A$excess[[1]]) || !is.null(A$excess[[2]])) {
                ng <- A$n_genes
                own <- result[1:ng, , drop = FALSE]
                h0  <- result[(ng+1):(2*ng), , drop = FALSE]
                if (!is.null(A$excess[[1]]))
                    own <- own - A$lam[1] * .as_base(A$excess[[1]] %*% x)
                if (!is.null(A$excess[[2]]))
                    h0 <- h0 - A$lam[2] * .as_base(A$excess[[2]] %*% x)
                result <- rbind(own, h0)
            }
        } else {
            result <- banksy_forward_cpp(
                gs_i, gs_p, gs_x, A$n_genes, A$n_cells,
                ws$i, ws$p, ws$x, ws$ncol,
                A$group_idx, x,
                FALSE,
                matrix(0, 0, 0), matrix(0, 0, 0),
                matrix(0, 0, 0), matrix(0, 0, 0),
                A$lam, NULL, NULL)

            ng <- A$n_genes
            own <- result[1:ng, , drop = FALSE]
            h0  <- result[(ng+1):(2*ng), , drop = FALSE]
            cs <- colSums(x)
            own <- A$lam[1] * (own - outer(A$mu[[1]], cs)) / A$sd[[1]]
            h0  <- A$lam[2] * (h0  - outer(A$mu[[2]], cs)) / A$sd[[2]]
            if (!is.null(A$excess[[1]]))
                own <- own - A$lam[1] * .as_base(A$excess[[1]] %*% x)
            if (!is.null(A$excess[[2]]))
                h0 <- h0 - A$lam[2] * .as_base(A$excess[[2]] %*% x)
            result <- rbind(own, h0)
        }
        result
    } else {
        cs <- colSums(x)
        own <- .as_base(A$gcm %*% x)
        own <- A$lam[1] * (own - outer(A$mu[[1]], cs)) / A$sd[[1]]
        if (!is.null(A$excess[[1]]))
            own <- own - A$lam[1] * .as_base(A$excess[[1]] %*% x)
        Wx <- .as_base(A$W %*% x)
        h0 <- .as_base(A$gcm %*% Wx)
        h0 <- A$lam[2] * (h0 - outer(A$mu[[2]], cs)) / A$sd[[2]]
        if (!is.null(A$excess[[2]]))
            h0 <- h0 - A$lam[2] * .as_base(A$excess[[2]] %*% x)
        rbind(own, h0)
    }
}

.banksy_adjoint <- function(A, x, k) {
    ng <- A$n_genes
    xo <- x[1:ng, , drop = FALSE]
    xh <- x[(ng+1):(2*ng), , drop = FALSE]

    if (isTRUE(.banksy_sp$active)) {
        # With split_scale the device applies each group's sd / mu inside the
        # loop (they vary by group, so they cannot be corrected afterwards);
        # without it, the inputs are pre-scaled here and the device shift is
        # zero.
        uo <- if (A$split_scale) xo else xo / A$sd[[1]]
        uh <- if (A$split_scale) xh else xh / A$sd[[2]]
        r <- matrix(.C(.banksy_sp$sym$adj, as.double(uo), as.double(uh),
                       as.integer(k), as.double(A$lam),
                       out = double(as.double(A$n_cells) * k))$out,
                    A$n_cells, k)
        if (!A$split_scale) {
            adj_o <- colSums(A$mu[[1]] * uo)
            adj_h <- colSums(A$mu[[2]] * uh)
            r <- r - matrix(A$lam[1] * adj_o + A$lam[2] * adj_h,
                            A$n_cells, k, byrow = TRUE)
        }
        if (!is.null(A$excess[[1]]))
            r <- r - A$lam[1] * .as_base(crossprod(A$excess[[1]], xo))
        if (!is.null(A$excess[[2]]))
            r <- r - A$lam[2] * .as_base(crossprod(A$excess[[2]], xh))
        return(r)
    }

    if (isTRUE(A$has_groups)) {
        ws <- A$w_slots
        gs_i <- A$gcm_slots$i
        gs_p <- A$gcm_slots$p
        gs_x <- A$gcm_slots$x

        if (A$split_scale) {
            if (!is.null(A$valid[[1]])) xo[!A$valid[[1]], ] <- 0
            if (!is.null(A$valid[[2]])) xh[!A$valid[[2]], ] <- 0

            r <- banksy_adjoint_cpp(
                gs_i, gs_p, gs_x, A$n_genes, A$n_cells,
                ws$i, ws$p, ws$x, ws$ncol,
                A$group_idx,
                xo, xh,
                numeric(k), numeric(k),
                TRUE, A$mu[[1]], A$sd[[1]], A$mu[[2]], A$sd[[2]],
                A$lam)

            if (!is.null(A$excess[[1]]))
                r <- r - A$lam[1] * .as_base(crossprod(A$excess[[1]], xo))
            if (!is.null(A$excess[[2]]))
                r <- r - A$lam[2] * .as_base(crossprod(A$excess[[2]], xh))
        } else {
            xo_s <- xo / A$sd[[1]]
            xh_s <- xh / A$sd[[2]]
            adj_o <- colSums(A$mu[[1]] * xo_s)
            adj_h <- colSums(A$mu[[2]] * xh_s)

            r <- banksy_adjoint_cpp(
                gs_i, gs_p, gs_x, A$n_genes, A$n_cells,
                ws$i, ws$p, ws$x, ws$ncol,
                A$group_idx,
                xo_s, xh_s, adj_o, adj_h,
                FALSE,
                matrix(0, 0, 0), matrix(0, 0, 0),
                matrix(0, 0, 0), matrix(0, 0, 0),
                A$lam)

            if (!is.null(A$excess[[1]]))
                r <- r - A$lam[1] * .as_base(crossprod(A$excess[[1]], xo))
            if (!is.null(A$excess[[2]]))
                r <- r - A$lam[2] * .as_base(crossprod(A$excess[[2]], xh))
        }
        r
    } else {
        xo_s <- xo / A$sd[[1]]
        xh_s <- xh / A$sd[[2]]
        adj_o <- colSums(A$mu[[1]] * xo_s)
        r <- A$lam[1] * (.as_base(.crossmul(A$gcm, xo_s)) -
             matrix(adj_o, A$n_cells, k, byrow = TRUE))
        if (!is.null(A$excess[[1]]))
            r <- r - A$lam[1] * .as_base(crossprod(A$excess[[1]], xo))
        adj_h <- colSums(A$mu[[2]] * xh_s)
        ht <- .as_base(.crossmul(A$gcm, xh_s))
        ht <- .as_base(crossprod(A$W, ht))
        ht <- ht - matrix(adj_h, A$n_cells, k, byrow = TRUE)
        r <- r + A$lam[2] * ht
        if (!is.null(A$excess[[2]]))
            r <- r - A$lam[2] * .as_base(crossprod(A$excess[[2]], xh))
        r
    }
}
