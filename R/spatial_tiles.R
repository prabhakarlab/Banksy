.banksy_tile_neighbors <- function(coords, plan, tile, k, initial_halo, lower, upper) {
    core <- plan$cores[[tile]]
    center <- coords[core, , drop = FALSE]
    lower_core <- plan$lower[tile, ]
    upper_core <- plan$upper[tile, ]
    halo <- initial_halo
    query <- seq_along(core)
    ids <- matrix(0L, length(core), k)
    distances <- matrix(0, length(core), k)
    ties <- logical(length(core))
    direct <- is.double(coords) && ncol(coords) == 2L
    radius <- NULL
    while (length(query)) {
        lo <- lower_core - halo
        hi <- upper_core + halo
        tolerance <- 16 * .Machine$double.eps * max(1, abs(lo), abs(hi))
        if (!is.null(radius)) {
            locs <- center[query, , drop = FALSE]
            padding <- radius + 2 * tolerance
            lo <- pmax(lo, apply(locs - padding, 2L, min))
            hi <- pmin(hi, apply(locs + padding, 2L, max))
            radius <- NULL
        }
        margin <- rep(Inf, length(query))
        for (axis in seq_len(ncol(coords))) {
            if (lo[axis] > lower[axis]) {
                margin <- pmin(margin, center[query, axis] - lo[axis])
            }
            if (hi[axis] < upper[axis]) {
                margin <- pmin(margin, hi[axis] - center[query, axis])
            }
        }
        keep <- banksy_tile_box(coords, plan$cores, plan$lower, plan$upper, lo, hi)
        if (length(keep) > k + 2L || (direct && length(keep) == k + 2L)) {
            self <- core[query]
            nn <- if (direct) banksy_tile_knn(coords, keep, self, k + 2L) else
                dbscan::kNN(coords[keep, , drop = FALSE], k = k + 2L,
                            query = center[query, , drop = FALSE], sort = FALSE)
            if (!direct) self <- match(self, keep)
            pending <- banksy_tile_accept(nn, self, query, keep, margin, tolerance,
                                         ids, distances, ties, direct = direct)
            if (direct && length(pending) > 0L && length(pending) <= 64L) {
                # The last candidate bounds the distance needed for the retry.
                radius <- nn$dist[match(pending, query), k + 2L]
            }
            query <- pending
        }
        halo <- halo * 2
    }
    if (any(ties)) {
        # Match the full index's tie order for the ambiguous queries.
        nn <- dbscan::kNN(coords, k = k + 1L, query = center[ties, , drop = FALSE],
                          sort = FALSE)
        banksy_tile_accept(nn, core[ties], which(ties), integer(), numeric(),
                           0, ids, distances, ties, global = TRUE)
    }
    list(id = ids, dist = distances)
}

.banksy_tile_spacing <- function(extent, k, cells) {
    log_extent <- sort(log(pmax(extent, .Machine$double.eps)), decreasing = TRUE)
    # A narrow axis can span the whole tile within the estimated distance.
    max(exp((log(min(k / cells, 1)) + cumsum(log_extent)) / seq_along(log_extent)))
}

.spatial_tile_plan <- function(coords, tiles, k) {
    if (!is.numeric(coords) || any(!is.finite(coords)) || ncol(coords) < 2L)
        stop("spatial_tiles requires at least two finite coordinate columns")
    plan <- banksy_tile_plan(coords, tiles)
    lower <- apply(plan$lower, 2L, min)
    upper <- apply(plan$upper, 2L, max)
    global <- .banksy_tile_spacing(upper - lower, k, nrow(coords))
    extent <- plan$upper - plan$lower
    sizes <- lengths(plan$cores)
    local <- vapply(seq_along(sizes), function(i) {
        .banksy_tile_spacing(extent[i, ], k, sizes[i])
    }, numeric(1))
    margin <- pmax(2 * local, 1.5 * global)
    list(cores = plan$cores,
         neighbors = function(i) .banksy_tile_neighbors(coords, plan, i, k, margin[i], lower, upper))
}

.gram_spatial_source <- function(data, coords, tiles, k, graph_dir) {
    coords <- as.matrix(coords)
    if (nrow(coords) != ncol(data)) stop("supply coordinates for every cell")
    plan <- .spatial_tile_plan(coords, tiles, k)
    cores <- plan$cores
    paths <- file.path(graph_dir, paste0(seq_along(cores), ".rds"))
    read_cells <- vector("list", tiles)
    for (i in seq_along(cores)) {
        core <- cores[[i]]
        nn <- plan$neighbors(i)
        halo <- banksy_tile_remap(nn$id, core)
        read_cells[[i]] <- c(core, halo)
        slots <- banksy_gram_median_weights(nn$id, nn$dist)
        w <- new("dgCMatrix", i = slots$i, p = slots$p, x = slots$x,
                 Dim = c(length(read_cells[[i]]), length(core)))
        saveRDS(w, paths[[i]], compress = FALSE)
        rm(nn, w, slots)
    }
    counts <- lengths(cores)
    rm(plan, coords, cores)
    release <- NULL
    view <- if (inherits(data, "dgCMatrix")) {
        nonzeros <- diff(data@p)
        capacity <- max(vapply(read_cells, function(cells) sum(nonzeros[cells]), numeric(1)))
        rm(nonzeros)
        if (capacity > .Machine$integer.max)
            stop("expression tile exceeds the sparse matrix column pointer limit")
        workspace <- new.env(parent = emptyenv())
        release <- function() workspace$buffer <- NULL
        function(i) {
            if (is.null(workspace$buffer))
                workspace$buffer <- list(i = integer(capacity), x = numeric(capacity))
            .banksy_tile_sparse_view(data, read_cells[[i]], workspace$buffer)
        }
    } else {
        function(i) data[, read_cells[[i]], drop = FALSE]
    }
    list(genes = nrow(data), features = rownames(data), counts = counts,
         indices = function(i) read_cells[[i]][seq_len(counts[i])],
         data = view, release = release,
         weights = function(i) readRDS(paths[[i]]), read_cells = read_cells)
}

.banksy_tile_sparse_view <- function(data, cells, buffer = NULL) {
    slots <- banksy_tile_subset(data@i, data@p, data@x, cells, buffer)
    tile <- new("dgCMatrix")
    tile@Dim <- c(nrow(data), length(cells))
    tile@Dimnames <- list(rownames(data), colnames(data)[cells])
    tile@i <- slots$i
    tile@p <- slots$p
    tile@x <- slots$x
    tile
}

.gram_expression_density <- function(data) {
    if (!inherits(data, "dgCMatrix")) {
        # Sample evenly across disk-backed columns without reading the full assay.
        cells <- as.integer(seq.int(1, ncol(data), length.out = min(1024L, ncol(data))))
        data <- .asDgCMatrix(data[, cells, drop = FALSE])
    }
    data@p[length(data@p)] / (as.double(nrow(data)) * ncol(data))
}

.asDgCMatrix <- function(data) {
    if (!inherits(data, "IterableMatrix") || data@transpose)
        return(as(data, "dgCMatrix"))
    csc <- BPCells::write_matrix_memory(BPCells::convert_matrix_type(data, "double"),
                                       compress = FALSE)
    if (length(csc@index) > .Machine$integer.max)
        stop("expression tile exceeds the sparse matrix column pointer limit")
    matrix <- methods::new("dgCMatrix")
    matrix@Dim <- dim(csc)
    matrix@Dimnames <- dimnames(csc)
    matrix@p <- as.integer(csc@idxptr)
    matrix@i <- csc@index
    matrix@x <- csc@val
    if (isTRUE(methods::validObject(matrix, test = TRUE))) return(matrix)
    Matrix::sparseMatrix(i = csc@index, p = csc@idxptr, x = csc@val, index1 = FALSE,
                         dims = dim(csc), dimnames = dimnames(csc))
}

.checkSpatialTiles <- function(tiles, cells, group, spatial_mode, k) {
    if (is.null(cells) || !is.numeric(tiles) || length(tiles) != 1L || !is.finite(tiles) ||
        tiles < 2L || tiles != floor(tiles) || tiles > cells)
        stop("spatial_tiles must be a whole number between 2 and the cell count")
    if (!is.null(group) || spatial_mode != "kNN_median")
        stop("spatial_tiles requires an ungrouped dataset and kNN_median")
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
        k < 1 || k != floor(k) || k + 2 >= cells)
        stop("spatial_tiles requires a single positive k_geom and at least k_geom + 3 cells")
}

.banksy_tiled_weights <- function(coords, tiles, k) {
    coords <- as.matrix(coords)
    n <- nrow(coords)
    edges <- as.double(n) * k
    if (edges > .Machine$integer.max)
        stop("Lanczos spatial tiles require a graph with at most 2^31-1 entries. ",
             "Use Gram PCA for larger graphs.")
    plan <- .spatial_tile_plan(coords, tiles, k)
    rows <- integer(edges)
    weights <- numeric(edges)
    for (i in seq_along(plan$cores)) {
        nn <- plan$neighbors(i)
        slots <- banksy_gram_median_weights(nn$id, nn$dist)
        banksy_tile_scatter_weights(rows, weights, slots, plan$cores[[i]], k)
        rm(nn, slots)
    }
    new("dgCMatrix", i = rows, p = seq.int(0L, as.integer(edges), by = as.integer(k)),
        x = weights, Dim = rep.int(n, 2L))
}
