.runBanksyGram <- function(data, coordinates, group = NULL, lambda = 0.2,
                           npcs = 50L, split_scale = TRUE, scale_max = Inf,
                           k_geom = 15L, spatial_mode = "kNN_median",
                           chunk_size = 4096L, output_dir = NULL, verbose = TRUE,
                           ..., device = c("cpu", "cuda"), workers = NULL,
                           parallel_bpcells = FALSE, gpu_scaling = FALSE,
                           spatial_tiles = NULL) {
    if (!is.numeric(lambda) || !length(lambda) || anyNA(lambda) ||
        any(lambda < 0 | lambda > 1) || anyDuplicated(lambda))
        stop("lambda must contain distinct values in [0, 1]")
    if (length(chunk_size) != 1L || !is.finite(chunk_size) ||
        chunk_size < 1 || chunk_size > .Machine$integer.max ||
        chunk_size != floor(chunk_size))
        stop("chunk_size must be a positive integer")
    if (length(scale_max) != 1L || is.na(scale_max) || scale_max < 0)
        stop("scale_max must be non-negative")
    if (length(k_geom) != 1L)
        stop("Gram PCA requires one k_geom value")
    spatial_mode <- match.arg(spatial_mode, c("kNN_median", "kNN_r", "kNN_rn",
        "kNN_rank", "kNN_unif", "rNN_gauss"))

    if (length(npcs) != 1L || !is.finite(npcs) || npcs < 1 || npcs != floor(npcs))
        stop("npcs must be a positive integer")
    if (!is.null(spatial_tiles)) {
        .checkSpatialTiles(spatial_tiles, ncol(data), group, spatial_mode, k_geom)
        if (split_scale || ...length() != 0L)
            stop("spatial_tiles requires global scaling and default neighbor arguments")
        if (!is.null(workers) && !isTRUE(workers == 1L))
            stop("spatial_tiles processes one tile at a time")
        workers <- 1L
    }
    source <- .gram_source(data, coordinates, group)
    .checkLazyNpcs(npcs, source$genes, sum(source$counts))
    if (any(source$counts < 1L))
        stop("each sample must contain cells")
    if (split_scale && any(source$counts < 2L))
        stop("split scaling requires at least two cells per sample")
    device <- match.arg(device)
    paths <- function(x) is.list(x) && all(lengths(x) == 1L) &&
        all(vapply(x, is.character, logical(1)))
    disk_input <- !is.null(output_dir) && paths(data)
    bpcells_disk <- (parallel_bpcells || (!is.null(output_dir) && !is.null(workers))) &&
        .gram_bpcells_on_disk(data)
    file_input <- bpcells_disk || (disk_input && paths(coordinates))
    if (parallel_bpcells && !file_input) workers <- NULL
    workers <- .gram_worker_count(workers, length(source$counts), file_input)
    accelerator <- if (device == "cuda") .gram_cuda_symbol() else NULL
    if (!is.null(spatial_tiles) && !is.null(accelerator))
        .gram_cuda_tiles(accelerator)
    dirs <- .gram_directories(output_dir)
    on.exit(unlink(dirs$graphs, recursive = TRUE), add = TRUE)
    if (!is.null(dirs$output))
        on.exit(unlink(dirs$output, recursive = TRUE), add = TRUE)

    if (!is.null(spatial_tiles)) {
        source <- .gram_spatial_source(data, coordinates, spatial_tiles, k_geom, dirs$graphs)
        source$ram_tiles <- inherits(data, "dgCMatrix")
        if (device == "cpu" && !is.finite(scale_max))
            source$density <- .gram_expression_density(data)
    }

    run <- function(count) .gram_run(source = source, lambda = lambda, npcs = npcs,
        split_scale = split_scale, scale_max = scale_max, k_geom = k_geom,
        spatial_mode = spatial_mode, chunk_size = as.integer(chunk_size),
        dirs = dirs, verbose = verbose, accelerator = accelerator,
        workers = count, gpu_scaling = disk_input || gpu_scaling, ...)
    if (!bpcells_disk || workers == 1L || device == "cpu") return(run(workers))
    tryCatch(run(workers), error = function(e) {
        if (!grepl("Gram CUDA .* failed: (out of memory|cuBLAS status 3|cuSOLVER status 2)",
                   conditionMessage(e))) stop(e)
        if (verbose) message("Gram sample workers exceeded GPU memory. Retrying with one worker.")
        run(1L)
    })
}

.gram_bpcells_on_disk <- function(data) {
    if (!inherits(data, "IterableMatrix")) return(FALSE)
    files <- c("MatrixDir", "MatrixH5", "10xMatrixH5", "AnnDataMatrixH5")
    all(vapply(BPCells::all_matrix_inputs(data), inherits, logical(1), files))
}

.gram_source <- function(data, coordinates, group) {
    samples <- is.list(data) && is.null(dim(data))
    if (samples) {
        if (!is.null(group) || !is.list(coordinates) ||
            !length(data) || length(data) != length(coordinates))
            stop("supply one coordinate entry per sample and omit group")
        open <- function(i) {
            x <- data[[i]]
            if (is.character(x)) BPCells::open_matrix_dir(x) else x
        }
        first <- open(1L)
        genes <- nrow(first)
        features <- rownames(first)
        rm(first)
        counts <- vapply(seq_along(data), function(i) {
            x <- open(i)
            if (nrow(x) != genes || !identical(rownames(x), features))
                stop("genes differ in sample ", i)
            ncol(x)
        }, integer(1))
        offsets <- c(0, cumsum(as.double(counts)))
        indices <- function(i) seq.int(offsets[i] + 1, offsets[i + 1L])
        get_data <- open
        get_coords <- function(i) {
            coords <- coordinates[[i]]
            if (is.character(coords)) readRDS(coords) else coords
        }
    } else {
        genes <- nrow(data)
        features <- rownames(data)
        if (!is.null(group) && (length(group) != ncol(data) || anyNA(group)))
            stop("group must identify every cell")
        if (nrow(coordinates) != ncol(data))
            stop("coordinates must have one row per cell")
        groups <- if (is.null(group)) list(seq_len(ncol(data))) else
            split(seq_len(ncol(data)), match(group, unique(group)))
        counts <- lengths(groups)
        indices <- function(i) groups[[i]]
        if (length(groups) == 1L) {
            get_data <- function(i) data
            get_coords <- function(i) coordinates
        } else {
            get_data <- function(i) data[, groups[[i]], drop = FALSE]
            get_coords <- function(i) coordinates[groups[[i]], , drop = FALSE]
        }
    }
    list(genes = genes, features = features, counts = counts, indices = indices,
         data = get_data, coordinates = get_coords)
}

.gram_directories <- function(output_dir) {
    if (!is.null(output_dir) &&
        (file.exists(output_dir) || !dir.exists(dirname(output_dir))))
        stop("output_dir must name a new directory with an existing parent")
    graphs <- tempfile("banksy-graphs-")
    if (!dir.create(graphs))
        stop("cannot create temporary directory for neighbor graphs")
    output <- NULL
    final <- NULL
    if (!is.null(output_dir)) {
        final <- file.path(normalizePath(dirname(output_dir)), basename(output_dir))
        output <- tempfile(".banksy-scores-", tmpdir = dirname(final))
        if (!dir.create(output)) {
            unlink(graphs, recursive = TRUE)
            stop("cannot create temporary directory for scores")
        }
    }
    list(graphs = graphs, output = output, final = final)
}

.gram_timer <- function() {
    phases <- c("expression_io", "graph_io", "score_write", "neighbors",
                "scaling", "covariance", "eigen", "projection")
    phase <- stats::setNames(numeric(length(phases)), phases)
    list(timed = function(name, expr) {
        t0 <- proc.time()[["elapsed"]]
        out <- force(expr)
        phase[name] <<- phase[name] + proc.time()[["elapsed"]] - t0
        out
    }, elapsed = function() c(io = sum(phase[c("expression_io", "graph_io")]), phase))
}

.gram_thread_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")

.gram_cpu_budget <- function(env = Sys.getenv(.gram_thread_vars)) {
    threads <- suppressWarnings(as.integer(env))
    threads <- threads[!is.na(threads) & threads > 0L]
    configured <- if (length(threads)) max(threads) else Inf
    as.integer(min(configured, parallelly::availableCores(logical = FALSE)))
}

.gram_worker_count <- function(workers, n_samples, file_input,
                               cpu_budget = .gram_cpu_budget()) {
    if (is.null(workers)) {
        if (!file_input || n_samples == 1L) return(1L)
        return(as.integer(min(8L, n_samples, cpu_budget)))
    }
    if (length(workers) != 1L || !is.finite(workers) ||
        workers < 1 || workers != floor(workers))
        stop("workers must be a positive integer or NULL")
    count <- as.integer(min(workers, n_samples))
    if (count > 1L && !file_input)
        stop("multiple workers require sample paths, coordinate paths, and output_dir")
    count
}

.gram_cluster <- function(workers) {
    vars <- .gram_thread_vars
    original <- Sys.getenv(vars, unset = NA_character_)
    budget <- .gram_cpu_budget(original)
    do.call(Sys.setenv, as.list(stats::setNames(rep(max(1L, budget %/% workers), 3L), vars)))
    on.exit({
        Sys.unsetenv(vars[is.na(original)])
        do.call(Sys.setenv, as.list(original[!is.na(original)]))
    })
    cluster <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla")
    initialized <- FALSE
    on.exit(if (!initialized) parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, base::.libPaths, .libPaths())
    initialized <- TRUE
    cluster
}

.gram_weights <- function(source, i, cells, k_geom, spatial_mode, ...) {
    if (!is.null(source$weights)) return(source$weights(i))
    locs <- as.matrix(source$coordinates(i))
    if (nrow(locs) != cells || any(!is.finite(locs)))
        stop("invalid coordinates in sample ", i)
    if (spatial_mode == "kNN_median" && !length(list(...)))
        return(.medianWeightMatrix(locs, k_geom))
    knn <- computeNeighbors(locs, spatial_mode = spatial_mode, k_geom = k_geom,
                            compute_phi = FALSE, ...)
    .buildWeightMatrix(knn[knn[["to"]] > 0L, ], cells)
}

# A worker keeps its only sample until projection.
.gram_worker_cache <- new.env(parent = emptyenv())

.gram_set_worker_source <- function(source) {
    .gram_worker_cache$source <- source
    NULL
}

.gram_collect <- function(samples, source = cache$source, graph_files, split_scale, scale_max,
                          k_geom, spatial_mode, chunk_size, accelerator,
                          cache = .gram_worker_cache,
                          global = NULL, verbose = FALSE, gpu_scaling = FALSE, ...) {
    timer <- .gram_timer()
    timed <- timer$timed
    if (is.character(accelerator)) accelerator <- .gram_cuda_symbol()
    clipped <- is.finite(scale_max)
    cuda_scaling <- if (gpu_scaling && clipped && split_scale) .gram_cuda_scaling(accelerator)
    cuda_moments <- if (gpu_scaling && clipped && !split_scale && is.null(global) &&
        !is.null(source$weights)) .gram_cuda_scaling(accelerator)
    keep_sample <- length(samples) == 1L
    group_scales <- vector("list", length(samples))
    total <- NULL
    accumulate_tiles <- !is.null(source$weights) && (!clipped || !is.null(global))
    cuda_resident <- accumulate_tiles && !is.null(accelerator)
    if (accumulate_tiles && !cuda_resident)
        total <- .gram_empty_blocks(source$genes)
    if (accumulate_tiles && !clipped) x_sum <- numeric(source$genes)
    if (cuda_resident) {
        symbols <- .gram_cuda_tiles(accelerator)
        genes <- source$genes
        width <- min(chunk_size, max(source$counts))
        cuda <- timed("covariance", .Call(symbols[[1L]], genes, width,
            as.numeric(global$x$mu), as.numeric(global$x$sd),
            as.numeric(global$h$mu), as.numeric(global$h$sd), scale_max))
        on.exit(.Call(symbols[[4L]], cuda), add = TRUE)
    }
    for (j in seq_along(samples)) {
        i <- samples[j]
        if (verbose) message("Building Gram matrix, sample ", i, "/", length(graph_files))
        if (keep_sample && !is.null(cache$sample)) {
            x <- cache$sample$x
            w <- cache$sample$w
        } else {
            x <- timed("expression_io", .asDgCMatrix(source$data(i)))
            w <- if (is.null(global)) timed("neighbors",
                .gram_weights(source, i, ncol(x), k_geom, spatial_mode, ...))
            else timed("graph_io", readRDS(graph_files[i]))
            if (keep_sample)
                cache$sample <- list(x = x, w = w)
            else if (is.null(global) && is.null(source$weights))
                timed("graph_io", saveRDS(w, graph_files[i], compress = FALSE))
        }
        if (accumulate_tiles) {
            timed("covariance", if (cuda_resident) {
                .Call(symbols[[2L]], cuda, x@i, x@p, x@x, w@i, w@p, w@x)
            } else {
                banksy_gram_accumulate(x@i, x@p, x@x, w@i, w@p, w@x, source$genes,
                    chunk_size, as.numeric(global$x$mu), as.numeric(global$x$sd),
                    as.numeric(global$h$mu), as.numeric(global$h$sd), scale_max, total,
                    source$density)
            })
            if (!clipped) x_sum <- x_sum + .gram_core_sums(x, w)
            rm(x, w)
            next
        }
        if (!is.null(global)) {
            blocks <- timed("covariance",
                .gram_blocks(x, w, chunk_size, global, scale_max, accelerator))
        } else if (!is.null(cuda_scaling)) {
            scaled <- .gram_gpu_scaled_blocks(x, w, chunk_size, scale_max, cuda_scaling, timed)
            group_scales[[j]] <- scaled$scale
            blocks <- scaled$blocks
        } else if (clipped) {
            sums <- timed("scaling", if (is.null(cuda_moments)) .gram_moments(x, w)
                else .gram_gpu_global_moments(x, w, chunk_size, cuda_moments))
            if (split_scale) {
                group_scales[[j]] <- .gram_scale(sums, ncol(x))
                blocks <- timed("covariance",
                    .gram_blocks(x, w, chunk_size, group_scales[[j]], scale_max, accelerator))
            } else {
                blocks <- sums
            }
        } else {
            blocks <- timed("covariance", .gram_blocks(x, w, chunk_size, accelerator = accelerator))
            if (split_scale) {
                blocks <- timed("scaling", {
                    group_scales[[j]] <- .gram_scale(.gram_block_moments(blocks), ncol(x))
                    .gram_standardize(blocks, group_scales[[j]], ncol(x))
                })
            }
        }
        total <- if (is.null(total)) blocks else Map(`+`, total, blocks)
        rm(x, w, blocks)
    }

    if (accumulate_tiles) {
        if (!is.null(source$release)) source$release()
        if (cuda_resident) {
            if (isTRUE(source$ram_tiles)) gc(verbose = FALSE)
            total <- .gram_empty_blocks(genes)
            timed("covariance", .Call(symbols[[3L]], cuda, total))
        } else {
            # Use the same cross-product layout for sparse and dense tiles.
            timed("covariance", banksy_gram_transpose(total$cross))
        }
        if (clipped) total$h_sum <- NULL
        else total$x_sum <- x_sum
    }
    list(total = total, scales = group_scales, timings = timer$elapsed())
}

.gram_run <- function(source, lambda, npcs, split_scale, scale_max, k_geom,
                      spatial_mode, chunk_size, dirs, verbose, accelerator,
                      workers, ..., gpu_scaling = FALSE) {
    genes <- source$genes
    n_cells <- sum(source$counts)
    samples <- seq_along(source$counts)
    graph_files <- file.path(dirs$graphs, paste0(samples, ".rds"))
    timer <- .gram_timer()
    timed <- timer$timed
    cluster <- NULL
    batches <- list(samples)
    cache <- new.env(parent = emptyenv())
    eigen_accelerator <- accelerator
    if (workers > 1L) {
        cluster <- .gram_cluster(workers)
        on.exit(parallel::stopCluster(cluster), add = TRUE)
        parallel::clusterCall(cluster, .gram_set_worker_source, source)
        batches <- split(samples, rep_len(seq_len(workers), length(samples)))
        if (!is.null(accelerator)) accelerator <- "cuda"
    }
    apply_batches <- function(fun, ...) {
        if (is.null(cluster)) lapply(batches, fun, source = source, cache = cache, ...)
        # Each batch returns to the same process for every pass.
        else parallel::clusterApply(cluster, batches, fun, ...)
    }
    add <- function(x, y) Map(`+`, x, y)
    collect <- function(global = NULL) apply_batches(.gram_collect,
        graph_files = graph_files, split_scale = split_scale,
        scale_max = scale_max, k_geom = k_geom, spatial_mode = spatial_mode,
        chunk_size = chunk_size, accelerator = accelerator, global = global,
        verbose = verbose && workers == 1L, gpu_scaling = gpu_scaling, ...)
    if (verbose && workers > 1L)
        message("Accumulating covariance with ", workers, " sample workers")
    parts <- collect()
    stage <- Reduce(`+`, lapply(parts, `[[`, "timings"))
    total <- Reduce(add, lapply(parts, `[[`, "total"))
    group_scales <- vector("list", length(samples))
    global <- NULL
    if (split_scale) {
        for (j in seq_along(batches)) group_scales[batches[[j]]] <- parts[[j]]$scales
    }
    rm(parts)
    if (!split_scale) {
        clipped <- is.finite(scale_max)
        global <- .gram_scale(if (clipped) total else .gram_block_moments(total), n_cells)
        if (clipped) {
            rm(total)
            if (!is.null(eigen_accelerator) && isTRUE(source$ram_tiles)) gc(verbose = FALSE)
            parts <- collect(global)
            total <- Reduce(add, lapply(parts, `[[`, "total"))
            stage <- stage + Reduce(`+`, lapply(parts, `[[`, "timings"))
            rm(parts)
        } else {
            total <- timed("scaling", .gram_standardize(total, global, n_cells))
        }
    }

    features <- source$features
    if (is.null(features)) features <- as.character(seq_len(genes))
    fits <- lapply(lambda, function(lam) timed("eigen",
        .gram_eigen(total, lam, npcs, n_cells, features, eigen_accelerator)))
    names(fits) <- sprintf("PCA_M0_lam%s", lambda)
    rm(total)
    if (!is.null(eigen_accelerator) && isTRUE(source$ram_tiles))
        gc(verbose = FALSE, full = FALSE)
    if (is.null(dirs$output) && is.null(cluster)) {
        projector <- .gram_cuda_projector(accelerator, scale_max)
        assemble <- length(samples) > 1L
        if (assemble) {
            embeddings <- lapply(fits, function(fit) matrix(0, n_cells, npcs))
            cell_names <- rep(NA_character_, n_cells)
        }
        unnamed <- FALSE
        for (i in samples) {
            if (verbose) message("Projecting sample ", i, "/", length(samples))
            sample <- .gram_projection_input(source, i, graph_files, cache, timed)
            scale <- if (split_scale) group_scales[[i]] else global
            if (assemble) idx <- source$indices(i)
            for (j in seq_along(fits)) {
                scores <- timed("projection", .gram_project(sample$x, sample$w, scale,
                    fits[[j]]$loadings, lambda[j], chunk_size, scale_max, projector))
                if (assemble) {
                    embeddings[[j]][idx, ] <- scores
                } else {
                    fits[[j]]$embeddings <- scores
                }
            }
            if (assemble) {
                if (is.null(rownames(scores))) unnamed <- TRUE
                else cell_names[idx] <- rownames(scores)
            }
            rm(sample, scores)
        }
        if (assemble) {
            if (unnamed) cell_names <- NULL
            for (j in seq_along(fits)) {
                dimnames(embeddings[[j]]) <- list(cell_names, colnames(fits[[j]]$loadings))
                fits[[j]]$embeddings <- embeddings[[j]]
            }
        }
    } else {
        output <- if (is.null(dirs$output)) dirs$graphs else dirs$output
        for (j in seq_along(fits)) {
            dir.create(file.path(output, names(fits)[j]))
            fits[[j]]$score_files <- file.path(names(fits)[j], paste0("sample-", samples, ".rds"))
        }
        if (verbose && workers > 1L)
            message("Projecting scores with ", workers, " sample workers")
        projected <- apply_batches(.gram_write_scores,
            graph_files = graph_files, fits = fits, lambda = lambda,
            chunk_size = chunk_size, scale_max = scale_max,
            group_scales = group_scales, global = global, output = output,
            verbose = verbose && workers == 1L, accelerator = accelerator)
        stage <- stage + Reduce(`+`, projected)
        if (is.null(dirs$output)) {
            for (j in seq_along(fits)) {
                fits[[j]]$embeddings <- .gram_read_scores(output, fits[[j]], n_cells, npcs)
                fits[[j]]$score_files <- NULL
            }
        }
    }

    if (!is.null(source$release)) source$release()
    result <- list(fits = fits, cells = n_cells, sample_sizes = source$counts,
                   workers = workers,
                   timings = stage + timer$elapsed())
    if (!is.null(dirs$output)) {
        result$output_dir <- dirs$final
        saveRDS(result, file.path(dirs$output, "manifest.rds"))
        if (file.exists(dirs$final) || !file.rename(dirs$output, dirs$final))
            stop("cannot publish score directory")
    }
    result
}

.gram_projection_input <- function(source, i, graph_files, cache, timed) {
    sample <- cache$sample
    if (!is.null(sample)) {
        cache$sample <- NULL
        return(sample)
    }
    list(x = timed("expression_io", .asDgCMatrix(source$data(i))),
         w = timed("graph_io", readRDS(graph_files[i])))
}

.gram_read_scores <- function(output, fit, n_cells, npcs) {
    embeddings <- matrix(0, n_cells, npcs)
    cells <- rep(NA_character_, n_cells)
    named <- TRUE
    for (file in fit$score_files) {
        sample <- readRDS(file.path(output, file))
        embeddings[sample$cell_index, ] <- sample$scores
        if (is.null(rownames(sample$scores))) named <- FALSE
        else cells[sample$cell_index] <- rownames(sample$scores)
    }
    dimnames(embeddings) <- list(if (named) cells, colnames(fit$loadings))
    embeddings
}

.gram_write_scores <- function(samples, source = cache$source, graph_files, fits, lambda,
                               chunk_size, scale_max, group_scales, global,
                               output, verbose, accelerator = NULL,
                               cache = .gram_worker_cache) {
    timer <- .gram_timer()
    timed <- timer$timed
    projector <- .gram_cuda_projector(accelerator, scale_max)
    for (i in samples) {
        if (verbose) message("Projecting sample ", i, "/", length(graph_files))
        sample <- .gram_projection_input(source, i, graph_files, cache, timed)
        scale <- if (is.null(global)) group_scales[[i]] else global
        idx <- source$indices(i)
        for (j in seq_along(fits)) {
            fit <- fits[[j]]
            scores <- timed("projection", .gram_project(sample$x, sample$w, scale,
                fit$loadings, lambda[j], chunk_size, scale_max, projector))
            timed("score_write", saveRDS(list(cell_index = idx, scores = scores),
                                        file.path(output, fit$score_files[i]), compress = FALSE))
        }
        rm(sample, scores)
    }
    timer$elapsed()
}

.gram_moments <- function(x, w) {
    banksy_gram_moments(x@i, x@p, x@x, w@i, w@p, w@x, nrow(x))
}

.gram_cuda_symbol <- function() {
    path <- Sys.getenv("BANKSY_GRAM_CUDA_LIB")
    if (!nzchar(path))
        path <- system.file("cuda", "libbanksygram.so", package = "Banksy")
    if (!nzchar(path) || !file.exists(path))
        stop("Build the Gram CUDA library and set BANKSY_GRAM_CUDA_LIB")
    getNativeSymbolInfo("banksy_gram_cuda", PACKAGE = dyn.load(path))
}

.gram_cuda_tiles <- function(accelerator) {
    symbols <- paste0("banksy_gram_cuda_", c("begin", "add", "end", "free"))
    tryCatch(lapply(symbols, getNativeSymbolInfo, PACKAGE = accelerator$dll),
        error = function(e) stop("Rebuild the Gram CUDA library to use spatial_tiles", call. = FALSE))
}

.gram_cuda_projector <- function(accelerator, scale_max) {
    if (is.null(accelerator) || !is.finite(scale_max)) return(NULL)
    if (is.character(accelerator)) accelerator <- .gram_cuda_symbol()
    tryCatch(getNativeSymbolInfo("banksy_gram_cuda_project_clipped", PACKAGE = accelerator$dll),
             error = function(e) NULL)
}

.gram_cuda_scaling <- function(accelerator) {
    if (is.null(accelerator)) return(NULL)
    symbols <- c(scale = "banksy_gram_cuda_scale_sample",
                 free = "banksy_gram_cuda_free_sample",
                 accumulate = "banksy_gram_cuda_accumulate_sample")
    tryCatch(lapply(symbols, getNativeSymbolInfo, PACKAGE = accelerator$dll),
             error = function(e) NULL)
}

.gram_gpu_global_moments <- function(x, w, chunk_size, cuda) {
    genes <- nrow(x)
    cells <- ncol(w)
    sums <- list(x_sum = numeric(genes), x_sq = numeric(genes),
                 h_sum = numeric(genes), h_sq = numeric(genes))
    sample <- .Call(cuda$scale, x@i, x@p, x@x, w@i, w@p, w@x, genes, chunk_size, sums)
    .Call(cuda$free, sample)
    near_constant <- function(total, squares) {
        centered <- squares - total * (total / cells)
        any(squares > 0 & centered <= 256 * .Machine$double.eps * squares)
    }
    if (near_constant(sums$x_sum, sums$x_sq) || near_constant(sums$h_sum, sums$h_sq))
        return(.gram_moments(x, w))
    sums
}

.gram_gpu_scaled_blocks <- function(x, w, chunk_size, scale_max, cuda, timed) {
    genes <- nrow(x)
    cells <- ncol(w)
    sums <- list(x_sum = numeric(genes), x_sq = numeric(genes),
                 h_sum = numeric(genes), h_sq = numeric(genes))
    sample <- timed("scaling", do.call(.Call, list(cuda$scale, x@i, x@p, x@x,
        w@i, w@p, w@x, genes, chunk_size, sums)))
    on.exit(do.call(.Call, list(cuda$free, sample)))

    # Near-constant features need the CPU's extended-precision sums.
    near_constant <- function(sums, squares) {
        centered <- squares - sums * (sums / cells)
        any(squares > 0 & centered <= 256 * .Machine$double.eps * squares)
    }
    scale <- timed("scaling", {
        if (near_constant(sums$x_sum, sums$x_sq) || near_constant(sums$h_sum, sums$h_sq))
            sums <- .gram_moments(x, w)
        .gram_scale(sums, cells)
    })
    blocks <- timed("covariance", {
        out <- .gram_empty_blocks(genes)
        do.call(.Call, list(cuda$accumulate, sample, cells, genes, chunk_size,
            scale$x$mu, scale$x$sd, scale$h$mu, scale$h$sd, scale_max, out))
        out$h_sum <- NULL
        out
    })
    list(scale = scale, blocks = blocks)
}

.gram_empty_blocks <- function(genes) {
    list(own = matrix(0, genes, genes), cross = matrix(0, genes, genes),
         nbr = matrix(0, genes, genes), h_sum = numeric(genes))
}

.gram_blocks <- function(x, w, chunk_size, scale = NULL, scale_max = Inf,
                         accelerator = NULL) {
    genes <- nrow(x)
    args <- list(x@i, x@p, x@x, w@i, w@p, w@x, genes, chunk_size,
                 as.numeric(scale$x$mu), as.numeric(scale$x$sd),
                 as.numeric(scale$h$mu), as.numeric(scale$h$sd), scale_max)
    if (is.null(accelerator)) {
        out <- do.call(banksy_gram_accumulate, args)
    } else {
        out <- .gram_empty_blocks(genes)
        do.call(.Call, c(list(accelerator), args, list(out)))
    }
    if (is.null(scale)) out$x_sum <- .gram_core_sums(x, w)
    else out$h_sum <- NULL
    out
}

.gram_core_sums <- function(x, w) {
    if (ncol(w) == ncol(x)) Matrix::rowSums(x)
    else banksy_gram_core_sums(x@i, x@x, x@p[ncol(w) + 1L], nrow(x))
}

.gram_block_moments <- function(blocks) {
    list(x_sum = blocks$x_sum, h_sum = blocks$h_sum,
         x_sq = diag(blocks$own), h_sq = diag(blocks$nbr))
}

.gram_scale <- function(moments, cells) {
    stats <- function(sums, squares) {
        mu <- sums / cells
        centered <- squares - sums * mu
        # Raw moments lose precision when a feature is constant.
        roundoff <- 16 * .Machine$double.eps * abs(squares)
        sd <- sqrt(pmax(centered / (cells - 1), 0))
        sd[centered <= roundoff] <- 1
        list(mu = mu, sd = sd)
    }
    list(x = stats(moments$x_sum, moments$x_sq),
         h = stats(moments$h_sum, moments$h_sq))
}

.gram_standardize <- function(blocks, scale, cells) {
    std <- function(block, a, b, symmetric)
        banksy_gram_standardize(block, a$mu, a$sd, b$mu, b$sd, cells, symmetric)
    list(own = std(blocks$own, scale$x, scale$x, TRUE),
         cross = std(blocks$cross, scale$x, scale$h, FALSE),
         nbr = std(blocks$nbr, scale$h, scale$h, TRUE))
}

.gram_eigen <- function(blocks, lambda, npcs, cells, features, accelerator = NULL) {
    weights <- getLambdas(lambda, n_harmonics = 1)
    gram <- banksy_gram_matrix(blocks$own, blocks$cross, blocks$nbr, weights)
    total_var <- sum(diag(gram)) / (cells - 1)
    if (is.null(accelerator)) {
        fit <- banksy_gram_eigen(gram, npcs)
    } else {
        symbol <- getNativeSymbolInfo("banksy_gram_cuda_eigen", PACKAGE = accelerator$dll)
        fit <- list(values = numeric(npcs), vectors = matrix(0, nrow(gram), npcs))
        do.call(.Call, list(symbol, gram, npcs, fit))
    }
    idx <- seq_len(npcs)
    loadings <- fit$vectors[, rev(idx), drop = FALSE]
    dimnames(loadings) <- list(c(features, paste0(features, ".m0")), paste0("PC", idx))
    list(loadings = loadings, stdev = sqrt(pmax(fit$values[rev(idx)], 0) / (cells - 1)),
         total_var = total_var)
}

.gram_project <- function(x, w, scale, loadings, lambda, chunk_size, scale_max,
                          projector = NULL) {
    genes <- seq_len(nrow(x))
    weights <- getLambdas(lambda, n_harmonics = 1)
    u <- weights[1L] * loadings[genes, , drop = FALSE]
    v <- weights[2L] * loadings[nrow(x) + genes, , drop = FALSE]
    if (is.finite(scale_max)) {
        args <- list(x@i, x@p, x@x, w@i, w@p, w@x,
            u, v, chunk_size, scale$x$mu, scale$x$sd, scale$h$mu, scale$h$sd, scale_max)
        if (is.null(projector)) {
            scores <- do.call(banksy_gram_project_clipped, args)
        } else {
            scores <- matrix(0, ncol(w), ncol(loadings))
            do.call(.Call, c(list(projector), args, list(scores)))
        }
    } else {
        u <- u / scale$x$sd
        v <- v / scale$h$sd
        offset <- as.numeric(crossprod(scale$x$mu, u) + crossprod(scale$h$mu, v))
        scores <- t(banksy_gram_project(x@i, x@p, x@x, w@i, w@p, w@x,
                                        t(u), t(v), offset))
    }
    dimnames(scores) <- list(colnames(x)[seq_len(ncol(w))], colnames(loadings))
    scores
}
