#' Run PCA on a BANKSY matrix.
#'
#' @details
#' This function runs PCA on the BANKSY matrix
#' (see \link[Banksy]{getBanksyMatrix}) with features scaled to zero mean and
#' unit standard deviation.
#'
#' With \code{lazy=TRUE}, BANKSY computes the kNN graph and runs PCA without
#' materializing the full BANKSY matrix. The default solver uses a linear
#' operator for C++ Lanczos SVD. The Gram solver uses a matrix of feature
#' cross-products. Both lazy solvers require \code{M=0} (no AGF).
#'
#' @param se A \code{SpatialExperiment},
#' \code{SingleCellExperiment} or \code{SummarizedExperiment}
#'   object with \code{computeBanksy} ran (not required when \code{lazy=TRUE}).
#'   Omit \code{se} when you supply \code{samples}.
#' @param use_agf A logical vector specifying whether to use the AGF for
#'   computing principal components. Requires \code{lazy=FALSE} for positive harmonics.
#' @param lambda A numeric vector in \eqn{\in [0,1]} specifying a spatial
#'   weighting parameter. Larger values (e.g. 0.8) incorporate more spatial
#'   neighborhood and find spatial domains, while smaller values (e.g. 0.2)
#'   perform spatial cell-typing.
#' @param npcs An integer scalar specifying the number of principal components
#'   to compute.
#' @param assay_name A string scalar specifying the name of the assay used in
#'   \code{computeBanksy}.
#' @param scale A logical scalar specifying whether to scale features before
#'   PCA. Defaults to TRUE. Ignored when \code{lazy=TRUE} (always scales).
#' @param group A string scalar specifying a grouping variable for samples in
#'   \code{se}. This is used to scale the samples in each group separately.
#'   When \code{lazy=TRUE}, also used for per-group kNN computation.
#' @param M Advanced usage. An integer vector specifying the highest azimuthal
#'   Fourier harmonic to use. If specified, overwrites the \code{use_agf}
#'   argument. Requires \code{lazy=FALSE} for positive harmonics.
#' @param seed Seed for PCA. The C++ and R lazy solvers use a fixed starting
#'   vector by default. Supply a seed to vary the starting vector.
#' @param lazy A logical scalar. If TRUE, compute PCA directly without
#'   materializing the full BANKSY matrix. Default TRUE.
#' @param pca_backend A string scalar specifying the PCA backend when
#'   \code{lazy=TRUE}. \code{"cpp"} (default) uses C++ irlba for lower memory
#'   and faster runtime. \code{"r"} uses R's irlba package.
#'   \code{"bpcells"} uses the experimental BPCells SVD and accepts expression
#'   in memory or on disk.
#'   \code{"gram"} computes PCA from the feature Gram matrix.
#' @param coord_names A string vector specifying the names in \code{colData}
#'   corresponding to spatial coordinates. Only used when \code{lazy=TRUE}.
#' @param k_geom An integer scalar specifying the number of neighbors to use.
#'   Only used when \code{lazy=TRUE}.
#' @param spatial_mode A string scalar specifying the kernel for neighborhood
#'   computation. Only used when \code{lazy=TRUE}.
#' @param split_scale A logical scalar specifying whether to scale features
#'   per group for lazy object input or per sample for \code{samples}.
#' @param num_cores An integer scalar specifying the number of cores for
#'   parallel kNN and per-group matrix materialization via mclapply. The
#'   latter is forked for disk-backed input only. Only used when
#'   \code{lazy=TRUE}, \code{group} is not NULL, and the backend is not
#'   \code{"gram"}. Defaults to sequential.
#' @param verbose A logical scalar specifying verbosity.
#' @param ... Additional arguments passed to \code{computeNeighbors} when
#'   \code{lazy=TRUE}.
#' @param samples A list of normalized genes-by-cells matrices or BPCells
#'   matrix directory paths. Use \code{pca_backend = "gram"}.
#'   Each sample must contain the same genes in the same order.
#' @param coordinates For \code{samples}, a list of coordinate matrices or RDS
#'   file paths. Supply coordinates in the cell order of each sample.
#' @param output_dir For lazy Gram PCA, the path to a new directory for
#'   score files. The parent directory must exist. Omit it to return
#'   all scores in memory.
#' @param workers Number of parallel workers for Gram PCA. With sample and
#'   coordinate files and \code{output_dir}, the default uses up to eight
#'   workers, limited by the sample count and available CPUs. With object input,
#'   set the worker count explicitly and supply a disk-backed BPCells assay
#'   and \code{output_dir}. Set \code{workers = 1L} for sequential processing.
#'   GPU workers share the visible GPU.
#' @param device The compute device for lazy PCA. Use \code{"cpu"} (default)
#'   or \code{"cuda"}. For \code{"cpp"}, CUDA accelerates sparse matrix
#'   products in grouped runs. Set \code{BANKSY_CUSPARSE_LIB} to the library path.
#'   For \code{"gram"}, set \code{BANKSY_GRAM_CUDA_LIB} to the CUDA library path.
#'   CUDA accelerates Gram accumulation, eigendecomposition, and capped score
#'   projection. With file input and output, it also computes capped split-scaling
#'   statistics. Samples with near-constant features use CPU statistics.
#' @param scale_max Upper cap for z-scores in lazy PCA. The default is \code{Inf}.
#'   Use \code{10} to match SeuratWrappers.
#'
#' @param spatial_tiles Optional number of spatial tiles for one ungrouped
#'   dataset. Requires lazy M=0 PCA, one \code{k_geom} value, and
#'   \code{spatial_mode = "kNN_median"}. Both backends preserve neighbors across
#'   tile boundaries and scale over all cells. The \code{"cpp"} backend tiles
#'   the neighbor search and assembles one sparse graph for Lanczos.
#'   The \code{"gram"} backend also processes expression one tile at a time.
#'   CUDA Gram requires a build of the CUDA library with tile support.
#'
#' @importFrom irlba prcomp_irlba irlba
#' @importFrom SingleCellExperiment reducedDim<-
#' @importFrom MatrixGenerics rowSds
#' @importFrom S4Vectors metadata
#' @importFrom SummarizedExperiment assay colData
#'
#' @return A SpatialExperiment / SingleCellExperiment / SummarizedExperiment
#'   object with PC coordinates in \code{reducedDims(se)}.
#'   With \code{output_dir}, the object records the score manifest path in
#'   \code{metadata(se)$BANKSY_params$score_manifest}.
#'   With \code{samples}, returns a list with one fit per lambda, cell counts,
#'   the worker count, and timings. Each fit contains loadings, component standard deviations,
#'   total variance, and score matrices or paths to score files. Each score
#'   file contains the scores and input cell indices for one sample.
#'
#' @export
#'
#' @examples
#' data(rings)
#' spe <- runBanksyPCA(rings, assay_name = "counts", lambda = 0.2, npcs = 20)
#'
runBanksyPCA <- function(se,
                         use_agf = FALSE,
                         lambda = 0.2,
                         npcs = 20L,
                         assay_name = NULL,
                         scale = TRUE,
                         group = NULL,
                         M = NULL,
                         seed = NULL,
                         lazy = TRUE,
                         pca_backend = c("cpp", "r", "bpcells", "gram"),
                         coord_names = NULL,
                         k_geom = 15L,
                         spatial_mode = c("kNN_median", "kNN_r",
                                          "kNN_rn", "kNN_rank",
                                          "kNN_unif", "rNN_gauss"),
                         split_scale = TRUE,
                         num_cores = NULL,
                         verbose = TRUE,
                         ...,
                         samples = NULL,
                         coordinates = NULL,
                         output_dir = NULL,
                         workers = NULL,
                         device = c("cpu", "cuda"),
                         scale_max = Inf,
                         spatial_tiles = NULL) {

    device <- match.arg(device)
    if (!lazy && device == "cuda") stop("CUDA requires lazy = TRUE")
    if (!is.null(output_dir) && !lazy) stop("output_dir requires lazy Gram PCA")
    if (!is.null(samples)) {
        if (!missing(se) || !lazy)
            stop("omit se and use lazy = TRUE with samples")
    } else {
        if (!is.null(coordinates)) stop("coordinates requires samples")
        if (is.null(output_dir) && !is.null(workers) && !isTRUE(workers == 1L))
            stop("multiple workers require samples or a Gram output directory")
    }

    if (!is.null(spatial_tiles) && (!lazy || !is.null(samples)))
        stop("spatial_tiles requires lazy PCA with an Experiment object")

    if (lazy) {
        # Lazy path: compute kNN + PCA without materializing BANKSY matrix
        if (use_agf || (!is.null(M) && max(M) > 0))
            stop("lazy=TRUE only supports M=0 (no AGF). Use lazy=FALSE for AGF")
        spatial_mode <- match.arg(spatial_mode)
        pca_backend <- match.arg(pca_backend)
        if (!is.null(output_dir) && pca_backend != "gram")
            stop("output_dir requires lazy Gram PCA")
        stopifnot("scale_max must be a non-negative number" =
                      is.numeric(scale_max) && length(scale_max) == 1L &&
                      !is.na(scale_max) && scale_max >= 0)
        if (device == "cuda" && !pca_backend %in% c("cpp", "gram"))
            stop("CUDA requires pca_backend = 'cpp' or 'gram'")
        stopifnot("lambda values must be in [0,1]" =
                      all(lambda >= 0 & lambda <= 1))

        if (!is.null(samples)) {
            if (pca_backend != "gram")
                stop("samples requires pca_backend = 'gram'")
            if (!is.list(samples) || !is.list(coordinates))
                stop("samples and coordinates must be lists")
            return(.runBanksyGram(samples, coordinates, group = group,
                lambda = lambda, npcs = npcs, split_scale = split_scale,
                k_geom = k_geom, spatial_mode = spatial_mode, output_dir = output_dir,
                verbose = verbose, device = device,
                workers = workers, scale_max = scale_max, ...))
        }

        if (is.null(assay_name)) {
            assay_name <- SummarizedExperiment::assayNames(se)[1]
            if (verbose) message('Using assay: ', assay_name)
        }

        # Leave an IterableMatrix alone: coercing it would pull the whole
        # assay into memory, which is what disk-backed input avoids
        data_own <- assay(se, assay_name)
        if (!inherits(data_own, c('dgCMatrix', 'IterableMatrix')))
            data_own <- as(data_own, 'dgCMatrix')

        locs <- getLocs(se, coord_names)
        do_split_scale <- !is.null(group) && split_scale
        if (!is.null(spatial_tiles)) {
            .checkSpatialTiles(spatial_tiles, ncol(data_own), group, spatial_mode, k_geom)
            if (!pca_backend %in% c("cpp", "gram") ||
                (pca_backend == "cpp" && ...length() != 0L))
                stop("spatial_tiles requires the cpp or gram backend and default neighbor arguments")
        }

        if (pca_backend == "gram") {
            groups <- if (is.null(group)) NULL else colData(se)[, group]
            gram <- .runBanksyGram(data_own, locs, group = groups,
                lambda = lambda, npcs = npcs, split_scale = do_split_scale,
                k_geom = k_geom, spatial_mode = spatial_mode, verbose = verbose,
                device = device, scale_max = scale_max,
                output_dir = output_dir, workers = workers, spatial_tiles = spatial_tiles, ...)
            if (is.null(output_dir)) {
                for (name in names(gram$fits)) {
                    fit <- gram$fits[[name]]
                    pca_x <- fit$embeddings
                    attr(pca_x, "percentVar") <- .pca_percent_var(fit$stdev^2, fit$total_var)
                    reducedDim(se, name) <- pca_x
                }
            } else {
                metadata(se)$BANKSY_params$score_manifest <-
                    file.path(gram$output_dir, "manifest.rds")
            }
            metadata(se)$BANKSY_params$lambda <- lambda
            metadata(se)$BANKSY_params$npcs <- npcs
            metadata(se)$BANKSY_params$pca_backend <- pca_backend
            return(se)
        }

        direct_weights <- spatial_mode == "kNN_median" && ...length() == 0L
        get_neighbors <- function(coords, verbose = FALSE, threaded = TRUE) {
            lapply(k_geom, function(kg) {
                if (direct_weights) return(.medianWeightMatrix(coords, kg, threaded))
                computeNeighbors(coords, spatial_mode = spatial_mode, k_geom = kg,
                                 verbose = verbose, compute_phi = FALSE, ...)
            })
        }

        # Compute kNN once (shared across lambda values)
        if (!is.null(spatial_tiles)) {
            group_idx <- list(seq_len(ncol(data_own)))
            group_knn <- list(list(.banksy_tiled_weights(locs, spatial_tiles, k_geom)))
        } else if (!is.null(group)) {
            groups_vec <- colData(se)[, group]
            ugroups <- unique(groups_vec)
            group_idx <- if (anyNA(groups_vec)) {
                lapply(ugroups, function(g) which(g == groups_vec))
            } else {
                unname(split(seq_along(groups_vec), match(groups_vec, ugroups)))
            }
            # Before computeNeighbors, which fails obscurely on empty groups
            .checkGroupIdx(group_idx)

            if (verbose) {
                message('Computing per-group neighbors')
                for (gr in seq_along(group_idx))
                    message('  ', ugroups[gr], ': ',
                            length(group_idx[[gr]]), ' cells')
            }

            group_locs <- lapply(group_idx, function(cid)
                locs[cid, , drop = FALSE])

            if (!is.null(num_cores) && num_cores > 1L &&
                .Platform$OS.type != 'windows') {
                if (verbose) message('  Parallel kNN: mclapply (',
                                     num_cores, ' cores)')
                group_knn <- parallel::mclapply(group_locs, get_neighbors,
                    threaded = FALSE, mc.cores = num_cores)
            } else {
                group_knn <- lapply(group_locs, get_neighbors)
            }
            rm(group_locs)
        } else {
            # lazy = TRUE stops above unless M = 0
            knn_list <- get_neighbors(locs, verbose)
            group_knn <- NULL
            group_idx <- NULL
        }

        if (!is.null(group_knn)) knn_list <- NULL
        .checkLazyNpcs(npcs, nrow(data_own), ncol(data_own))
        if (pca_backend != "bpcells") {
            banksy_op <- .banksy_lazy_setup(
                data_own, knn_list = knn_list, group_knn = group_knn,
                group_idx = group_idx, split_scale = do_split_scale,
                scale_max = scale_max, num_cores = num_cores, verbose = verbose)
        }

        for (lam in lambda) {
            if (verbose && length(lambda) > 1L)
                message('--- lambda = ', lam, ' ---')
            name <- sprintf("PCA_M0_lam%s", lam)

            result <- if (pca_backend == "bpcells") {
                .banksy_lazy_pca_core(
                    data_own, knn_list = knn_list, group_knn = group_knn,
                    group_idx = group_idx, lambda = lam, npcs = npcs,
                    split_scale = do_split_scale, scale_max = scale_max, seed = seed,
                    pca_backend = pca_backend, num_cores = num_cores,
                    verbose = verbose)
            } else {
                .banksy_lazy_solve(
                    banksy_op, lambda = lam, npcs = npcs, seed = seed,
                    pca_backend = pca_backend, verbose = verbose, device = device)
            }

            pca_x <- result$embeddings
            colnames(pca_x) <- paste0("PC", seq_len(npcs))
            attr(pca_x, "percentVar") <- .pca_percent_var(result$stdev^2, result$total_var)
            reducedDim(se, name) <- pca_x
        }

        metadata(se)$BANKSY_params$lambda <- lambda
        metadata(se)$BANKSY_params$npcs <- npcs
        metadata(se)$BANKSY_params$pca_backend <- pca_backend

        if (verbose) message('Done.')
        return(se)
    }

    # Standard path: materialize BANKSY matrix, then irlba
    checkBanksyPCA(as.list(environment()))

    # Get all combinations of M and lambdas
    param <- expand.grid(lambda, getM(use_agf, M))
    param_names <- sprintf("PCA_M%s_lam%s", param[, 2], param[, 1])

    # Compute PCs
    out <- mapply(function(m, lam) {
        joint <- getBanksyMatrix(
            se,
            M = m,
            lambda = lam,
            assay_name = assay_name,
            scale = scale,
            group = group
        )
        verbose.seed(seed)
        sd <- MatrixGenerics::rowSds(joint)
        joint <- joint[sd != 0, ]
        pca <- irlba::irlba(
            Matrix::t(joint), nv = npcs, nu = npcs,
            scale. = FALSE, center = TRUE)
        pca_x <- pca$u %*% diag(pca$d)
        colnames(pca_x) <- paste0("PC", seq_len(npcs))
        attr(pca_x, "percentVar") <- .pca_percent_var(pca$d^2 / (ncol(joint) - 1),
                                                     sum(sd^2))
        pca_x
    }, param[, 2], param[, 1], SIMPLIFY = FALSE)

    # Add PCs to Experiment
    for (i in seq(nrow(param))) reducedDim(se, param_names[i]) <- out[[i]]

    # Log
    metadata(se)$BANKSY_params$lambda <- lambda
    metadata(se)$BANKSY_params$npcs <- npcs
    metadata(se)$BANKSY_params$pca_seed <- seed

    se
}

.pca_percent_var <- function(component_var, total_var) {
    if (total_var > 0) 100 * component_var / total_var else numeric(length(component_var))
}

# Argument checks for runBanksyPCA
checkBanksyPCA <- function(params) {
    stopifnot("use_agf should be a logical vector" = 
                  is.logical(as.logical(params$use_agf)))
    stopifnot("lambda should be a numeric vector with each entry in [0,1]" = 
                  is.numeric(params$lambda) & 
                  max(params$lambda) <= 1 & 
                  min(params$lambda >= 0))
    stopifnot("npcs should be an integer scalar" = 
                  is.integer(as.integer(params$npcs)) & 
                  length(params$npcs) == 1)
}

#' Run UMAP on a BANKSY embedding.
#'
#' @details
#' This function runs UMAP on the principal components computed on the 
#' BANKSY matrix.   
#'
#' @param se A \code{SpatialExperiment},
#' \code{SingleCellExperiment} or \code{SummarizedExperiment}
#'   object with \code{computeBanksy} ran.
#' @param use_agf A logical vector specifying whether to use the AGF for
#'   computing UMAP.
#' @param lambda A numeric vector in \eqn{\in [0,1]} specifying a spatial
#'   weighting parameter. Larger values (e.g. 0.8) incorporate more spatial
#'   neighborhood and find spatial domains, while smaller values (e.g. 0.2)
#'   perform spatial cell-typing.
#' @param use_pcs A logical scalar specifying whether to run UMAP on PCs. If
#'   FALSE, runs on the BANKSY matrix.
#' @param npcs An integer scalar specifying the number of principal components
#'   to use if \code{use_pcs} is TRUE.
#' @param dimred A string scalar specifying the name of an existing
#'   dimensionality reduction result to use. Will overwrite \code{use_pcs} if
#'   supplied.
#' @param ndims An integer scalar specifying the number of dimensions to use if
#'   \code{dimred} is supplied.
#' @param assay_name A string scalar specifying the name of the assay used in
#'   \code{computeBanksy}.
#' @param scale A logical scalar specifying whether to scale features before
#'   UMAP. Only used when use_pcs is FALSE. Defaults to TRUE.
#' @param group A string scalar specifying a grouping variable for samples in
#'   \code{se}. This is used to scale the samples in each group separately.
#' @param n_neighbors An integer scalar specifying the number of neighbors to
#'   use for UMAP.
#' @param spread A numeric scalar specifying the effective scale of embedded
#'   points.
#' @param min_dist A numeric scalar specifying the effective min. dist. between
#'   embedded points.
#' @param n_epochs An integer scalar specifying the number of epochs to run
#'   UMAP optimization.
#' @param M Advanced usage. An integer vector specifying the highest azimuthal
#'   Fourier harmonic to use. If specified, overwrites the \code{use_agf}
#'   argument.
#' @param seed Seed for UMAP. If not specified, no seed is set. 
#' @param ... parameters to pass to uwot::umap
#'
#' @importFrom uwot umap
#' @importFrom SingleCellExperiment reducedDim<-
#' @importFrom S4Vectors metadata<-
#'
#' @return A SpatialExperiment / SingleCellExperiment / SummarizedExperiment
#'   object with UMAP coordinates in \code{reducedDims(se)}.
#'
#' @export
#'
#' @examples
#' data(rings)
#' spe <- runBanksyPCA(rings, assay_name = "counts", lambda = 0.2, npcs = 20)
#' spe <- runBanksyUMAP(spe, lambda = 0.2)
#'
runBanksyUMAP <- function(se,
                          use_agf = FALSE,
                          lambda = 0.2,
                          use_pcs = TRUE,
                          npcs = 20L,
                          dimred = NULL,
                          ndims = NULL,
                          assay_name = NULL,
                          scale = TRUE,
                          group = NULL,
                          n_neighbors = 30L,
                          spread = 3,
                          min_dist = 0.1,
                          n_epochs = 300L,
                          M = NULL,
                          seed = NULL,
                          ...) {
    # Check params
    checkBanksyUMAP(as.list(environment()))
    
    if (!is.null(dimred)) {
        # Use a custom dimensionality reduction
        ndims <- checkDimred(se, dimred, ndims)
        umap_input <- reducedDim(se, dimred)[, seq(ndims)]
        verbose.seed(seed)
        out <- umap(
            umap_input,
            n_neighbors = n_neighbors,
            min_dist = min_dist,
            n_epochs = n_epochs,
            spread = spread,
            ...
        )
        reducedDim(se, sprintf("UMAP_%s", dimred)) <- out
    } else {
        # Get all combinations of M and lambdas
        param <- expand.grid(lambda, getM(use_agf, M))
        param_names <- sprintf("UMAP_M%s_lam%s", param[, 2], param[, 1])
        if (use_pcs) checkPCA(se, param[, 2], param[, 1], npcs)
        # Compute UMAPs
        out <- mapply(function(m, lam) {
            if (!use_pcs) {
                umap_input <- t(getBanksyMatrix(
                    se,
                    assay_name = assay_name,
                    lambda = lam,
                    M = m,
                    scale = scale,
                    group = group
                ))
            } else {
                umap_input <- reducedDim(se, sprintf("PCA_M%s_lam%s", m, lam))
                umap_input <- umap_input[, seq(npcs)]
            }
            verbose.seed(seed)
            umap(
                umap_input,
                n_neighbors = n_neighbors,
                min_dist = min_dist,
                n_epochs = n_epochs,
                spread = spread,
                ...
            )
        }, param[, 2], param[, 1], SIMPLIFY = FALSE)

        # Add UMAPs to Experiment
        for (i in seq(nrow(param))) reducedDim(se, param_names[i]) <- out[[i]]
    }

    # Log
    metadata(se)$BANKSY_params$n_neighbors <- n_neighbors
    metadata(se)$BANKSY_params$min_dist <- min_dist
    metadata(se)$BANKSY_params$spread <- spread
    metadata(se)$BANKSY_params$umap_seed <- seed

    se
}

# Argument checks for runBanksyUMAP
checkBanksyUMAP <- function(params) {
    stopifnot("use_agf should be a logical vector" = 
                  is.logical(as.logical(params$use_agf)))
    stopifnot("lambda should be a numeric vector with each entry in [0,1]" = 
                  is.numeric(params$lambda) & 
                  max(params$lambda) <= 1 & 
                  min(params$lambda >= 0))
    stopifnot("use_pcs should be an integer scalar" = 
                  is.logical(params$use_pcs) & length(params$use_pcs) == 1)
    stopifnot("npcs should be an integer scalar" = 
                  is.integer(as.integer(params$npcs)) & 
                  length(params$npcs) == 1)
    stopifnot("n_neighbors should be an integer scalar" = 
                  is.integer(as.integer(params$n_neighbors)) & 
                  length(params$n_neighbors) == 1)
    stopifnot("spread should be a numeric scalar" = 
                  is.numeric(params$spread) & length(params$spread) == 1)
    stopifnot("min_dist should be a numeric scalar" = 
                  is.numeric(params$min_dist) & length(params$min_dist) == 1)
    stopifnot("n_epochs should be an integer scalar" =
                  is.integer(as.integer(params$n_epochs)) &
                  length(params$n_epochs) == 1)
}

