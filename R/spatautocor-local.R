#' @include spatautocor-param.R
NULL

# ============================================================================
# Local spatial autocorrelation: one value per cell and feature, as a
# composition of building blocks.
#
#   lag      x %*% M, M = spatial_smooth_operator(smoothing = 1)   (GiottoClass;
#            the operator of spatialSmoothParam, each cell's neighbour mean)
#   moments  analyzeData(x, featStatsParam, groups = <one group>,
#            stats = sum, sumsq, sum3, sum4)                        (GiottoClass)
#   test     local_autocor_values(): the statistic and its z-score
#            (local_moran_values(), local_getis_ord_values())
#
# The in-memory method is on a matrix. The combining step needs a cell's
# values and its lag together, so a disk backend adds its own method for its
# store, streaming the same blocks window by window (GiottoDisk).
# ============================================================================

# classes ####

#' @title Local spatial autocorrelation parameter classes
#' @name localAutoCorParam-class
#' @aliases localMoranParam-class localGetisOrdParam-class
#' @description
#' Parameter classes for local spatial autocorrelation of features over a
#' spatial network: one value per cell and feature. `localMoranParam` is
#' local Moran's I, `localGetisOrdParam` Getis-Ord Gi and Gi*. Both extend
#' the virtual `localAutoCorParam`. Build them with [localAutoCorParam()].
#' @exportClass localAutoCorParam
setClass("localAutoCorParam", contains = c("VIRTUAL", "analyzeParam"))

#' @rdname localAutoCorParam-class
#' @exportClass localMoranParam
setClass("localMoranParam", contains = "localAutoCorParam")

#' @rdname localAutoCorParam-class
#' @exportClass localGetisOrdParam
setClass("localGetisOrdParam", contains = "localAutoCorParam")

# the papers, shown once per session and listed by objCitations()
setMethod("methodCitation", signature("localMoranParam"), function(x, ...) {
    out <- utils::bibentry("Article",
        author = "Luc Anselin",
        title = "Local Indicators of Spatial Association -- LISA",
        journal = "Geographical Analysis", year = 1995, volume = 27,
        number = 2, pages = "93--115",
        doi = "10.1111/j.1538-4632.1995.tb00338.x")
    if (identical(x$variance, "conditional")) {
        out <- c(out, utils::bibentry("Article",
            author = c("Robert R. Sokal", "Neal L. Oden",
                "Barbara A. Thomson"),
            title = "Local Spatial Autocorrelation in a Biological Model",
            journal = "Geographical Analysis", year = 1998, volume = 30,
            number = 4, pages = "331--354"))
    }
    out
})

setMethod("methodCitation", signature("localGetisOrdParam"), function(x, ...) {
    c(utils::bibentry("Article",
        author = c("Arthur Getis", "J. K. Ord"),
        title = "The Analysis of Spatial Association by Use of Distance Statistics",
        journal = "Geographical Analysis", year = 1992, volume = 24,
        number = 3, pages = "189--206",
        doi = "10.1111/j.1538-4632.1992.tb00261.x"),
    utils::bibentry("Article",
        author = c("J. K. Ord", "Arthur Getis"),
        title = paste("Local Spatial Autocorrelation Statistics: Distributional",
            "Issues and an Application"),
        journal = "Geographical Analysis", year = 1995, volume = 27,
        number = 4, pages = "286--306",
        doi = "10.1111/j.1538-4632.1995.tb00912.x"))
})

# constructor ####

#' @title Local spatial autocorrelation parameters
#' @name localAutoCorParam
#' @description
#' Settings for local spatial autocorrelation: for every cell and feature, how
#' the cell's value relates to its neighbours' values in a spatial network.
#'
#' * `"moran"` -- local Moran's I (Anselin 1995):
#'   \eqn{I_i = z_i \sum_j w_{ij} z_j / m_2}, with \eqn{z} the feature's values
#'   minus their mean, \eqn{m_2 = \sum z^2 / n}, and \eqn{w_{ij}} the
#'   neighbours' weights normalized to sum to 1 per cell (each cell's
#'   neighbour mean, as `spdep::localmoran()` with `style = "W"`). Positive
#'   values mark cells similar to their neighbours (high among high, low among
#'   low), negative values cells unlike them. Significance is the
#'   randomisation null in closed form, as `spdep::localmoran()` computes it:
#'   `variance = "conditional"` (default, spdep's default) holds the cell's
#'   own value fixed and permutes the others (Sokal et al. 1998); `"total"`
#'   permutes all values (Anselin 1995).
#' * `"gi"` -- Getis-Ord Gi (Getis and Ord 1992): the share of a feature's
#'   total held by the cell's neighbours, \eqn{G_i = \sum_{j \ne i} w_{ij}
#'   x_j / \sum_{j \ne i} x_j}, with weights normalized per cell. High
#'   z-scores mark hot spots (high values around the cell), low ones cold
#'   spots.
#' * `"gi*"` -- Getis-Ord Gi*: the same with the cell itself included, with
#'   equal weights (each neighbour and the cell count once).
#'
#' The z-scores of Gi and Gi* are those of `spdep::localG()` (Ord and Getis
#' 1995). Cells without neighbours get `NA`.
#' **If you use it, please cite the original papers** (see References).
#' @param method `"moran"`, `"gi"` or `"gi*"`.
#' @param weighted logical. Weight neighbours by the network's `weight` column
#'   (in Giotto networks, the inverse distance) instead of equally. Not for
#'   `"gi*"`, whose self-weight has no distance.
#' @param variance `"conditional"` or `"total"`, the randomisation null of
#'   local Moran's I.
#' @param ... additional named entries to attach to `@param`.
#' @returns A concrete `localAutoCorParam` subclass object.
#' @references
#' Anselin, L. (1995). Local Indicators of Spatial Association -- LISA.
#' Geographical Analysis 27, 93-115. \doi{10.1111/j.1538-4632.1995.tb00338.x}
#'
#' Sokal, R. R., Oden, N. L. and Thomson, B. A. (1998). Local Spatial
#' Autocorrelation in a Biological Model. Geographical Analysis 30, 331-354.
#'
#' Getis, A. and Ord, J. K. (1992). The Analysis of Spatial Association by
#' Use of Distance Statistics. Geographical Analysis 24, 189-206.
#' \doi{10.1111/j.1538-4632.1992.tb00261.x}
#'
#' Ord, J. K. and Getis, A. (1995). Local Spatial Autocorrelation Statistics:
#' Distributional Issues and an Application. Geographical Analysis 27,
#' 286-306. \doi{10.1111/j.1538-4632.1995.tb00912.x}
#' @seealso [runLocalAutoCor()], [spatAutoCorParam()] for global
#'   autocorrelation
#' @examples
#' localAutoCorParam("moran")
#' localAutoCorParam("moran", weighted = TRUE, variance = "total")
#' localAutoCorParam("gi*")
#' @export
localAutoCorParam <- function(method = c("moran", "gi", "gi*"),
    weighted = FALSE, variance = c("conditional", "total"), ...) {
    method <- match.arg(method)
    checkmate::assert_flag(weighted)
    variance <- match.arg(variance)
    if (method == "gi*" && weighted) {
        stop("[localAutoCorParam] \"gi*\" uses equal weights: a cell's ",
            "weight on itself has no distance. Use weighted = FALSE, or \"gi\".",
            call. = FALSE)
    }
    cls <- if (method == "moran") "localMoranParam" else "localGetisOrdParam"
    p <- new(cls, param = list(...))
    p$method <- method
    p$weighted <- weighted
    if (method == "moran") p$variance <- variance
    p
}

# analyzeData(allMatrix, localAutoCorParam) ####

#' @rdname localAutoCorParam
#' @param x a feature x cell matrix (dense or sparse)
#' @param param a [localAutoCorParam-class]
#' @param network the spatial network: an `igraph` or a `data.frame` with
#'   `from`, `to` (cell IDs) and, for `weighted = TRUE`, `weight`. Edges count in both
#'   directions; a pair listed twice keeps the mean of its weights.
#' @returns `analyzeData()`: a list of two feature x cell matrices with the
#'   dimnames of `x`, `statistic` (local Moran's I, or Gi / Gi*) and `z` (its
#'   z-score; two-sided p-values are `2 * pnorm(-abs(z))`).
#' @export
setMethod("analyzeData",
    signature(x = "allMatrix", param = "localAutoCorParam"),
    function(x, param, ..., network) {
        cells <- colnames(x)
        if (is.null(cells) || is.null(rownames(x))) {
            stop("[local autocorrelation] `x` needs feature and cell IDs as dimnames.",
                call. = FALSE)
        }
        net <- if (inherits(network, "igraph")) {
            igraph::as_data_frame(network, what = "edges")
        } else {
            as.data.frame(network)
        }
        keep <- net$from %in% cells & net$to %in% cells
        weight <- if (isTRUE(param$weighted)) net$weight[keep] else 1
        M <- GiottoClass::spatial_smooth_operator(
            match(net$from[keep], cells), match(net$to[keep], cells),
            weight = weight, n = length(cells), smoothing = 1)
        lag <- as.matrix(x %*% M)
        st <- analyzeData(x, new("featStatsParam", param = list()),
            groups = stats::setNames(rep("all", length(cells)), cells),
            stats = c("sum", "sumsq", "sum3", "sum4"))
        # a cell without neighbours keeps its own value under smoothing = 1,
        # so its diagonal entry is 1; everyone else's is 0
        isolated <- Matrix::diag(M) == 1
        w2 <- Matrix::colSums(M * M)
        A <- M
        Matrix::diag(A) <- 0
        degree <- Matrix::colSums(A != 0)
        res <- local_autocor_values(param, x, lag, st, n = length(cells),
            w2 = w2, degree = degree, isolated = isolated)
        dimnames(res$statistic) <- dimnames(res$z) <- dimnames(x)
        res
    }
)

#' @title Local Moran's I from its building blocks
#' @name local_moran_values
#' @description
#' The statistic and z-score of [localAutoCorParam()] for a block of cells,
#' from the cells' values, their spatial lag (each cell's neighbour mean, the
#' operator of `GiottoClass::spatialSmoothParam(smoothing = 1)`) and
#' per-feature power sums over all cells. Exported for backends that compute
#' local Moran's I in windows of cells (GiottoDisk), so every backend uses
#' the same formulas: those of `spdep::localmoran(mlvar = TRUE)`.
#' @param x feature x cell matrix of values (a block of cells is fine)
#' @param lag matrix of the same shape: each cell's neighbour mean, with the
#'   neighbours' weights normalized to sum to 1 per cell
#' @param sums per-feature power sums over all `n` cells, one row per row of
#'   `x` in the same order: a data.frame with `total_expr`, `sumsq`, `sum3`,
#'   `sum4`, as `analyzeData(x, featStatsParam, groups =, stats =)` returns
#'   them for a single group
#' @param n number of cells the sums are taken over
#' @param w2 per column of `x`, the sum of the cell's squared normalized
#'   neighbour weights
#' @param isolated logical per column of `x`: cells without neighbours, which
#'   get `NA`
#' @param variance `"conditional"` or `"total"` (see [localAutoCorParam()])
#' @returns a list of two matrices shaped like `x`: `statistic` and `z`
#' @examples
#' x <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 1)
#' lag <- matrix(c(2, 2, 3, 4, 5, 5), nrow = 1)
#' sums <- data.frame(total_expr = sum(x), sumsq = sum(x^2), sum3 = sum(x^3),
#'     sum4 = sum(x^4))
#' local_moran_values(x, lag, sums, n = 6, w2 = rep(0.5, 6),
#'     isolated = rep(FALSE, 6))
#' @export
local_moran_values <- function(x, lag, sums, n, w2, isolated = NULL,
    variance = c("conditional", "total")) {
    variance <- match.arg(variance)
    x <- as.matrix(x)
    lag <- as.matrix(lag)
    stopifnot(identical(dim(x), dim(lag)), nrow(sums) == nrow(x),
        length(w2) == ncol(x))
    mu <- sums$total_expr / n
    m2 <- sums$sumsq / n - mu * mu
    m2[m2 <= 0] <- NA_real_ # a constant feature has no null
    z <- x - mu
    I <- z * (lag - mu) / m2
    cw2 <- rep(w2, each = nrow(x)) # per cell, matrix layout
    if (identical(variance, "total")) {
        m4 <- (sums$sum4 - 4 * mu * sums$sum3 + 6 * mu^2 * sums$sumsq -
            3 * n * mu^4) / n
        b2 <- m4 / (m2 * m2)
        E <- -1 / (n - 1)
        A <- (n - b2) / (n - 1)
        B <- (2 * b2 - n) / ((n - 1) * (n - 2))
        V <- A * cw2 + B * (1 - cw2) - E^2
    } else {
        E <- -(z * z) / ((n - 1) * m2)
        V <- (z / m2)^2 * (n / (n - 2)) * (cw2 - 1 / (n - 1)) *
            (m2 - z * z / (n - 1))
    }
    Z <- (I - E) / sqrt(V)
    if (!is.null(isolated) && any(isolated)) {
        I[, isolated] <- NA_real_
        Z[, isolated] <- NA_real_
    }
    Z[!is.finite(Z)] <- NA_real_
    list(statistic = I, z = Z)
}

#' @title Getis-Ord Gi and Gi* from their building blocks
#' @name local_getis_ord_values
#' @description
#' Gi or Gi* and their z-scores (as `spdep::localG()`) for a block of cells,
#' from the cells' values, their spatial lag (each cell's neighbour mean) and
#' per-feature sums over all cells. Exported, like [local_moran_values()], for
#' backends that work in windows of cells.
#' @inheritParams local_moran_values
#' @param sums per-feature sums over all `n` cells, one row per row of `x`:
#'   `total_expr` and `sumsq`
#' @param degree per column of `x`, the cell's number of neighbours (for
#'   `star = TRUE`)
#' @param star logical. `TRUE` for Gi* (the cell included, equal weights),
#'   `FALSE` for Gi (neighbours only, weights normalized per cell)
#' @returns a list of two matrices shaped like `x`: `statistic` and `z`
#' @examples
#' x <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 1)
#' lag <- matrix(c(2, 2, 3, 4, 5, 5), nrow = 1)
#' sums <- data.frame(total_expr = sum(x), sumsq = sum(x^2))
#' local_getis_ord_values(x, lag, sums, n = 6, w2 = rep(0.5, 6),
#'     degree = rep(2, 6))
#' @export
local_getis_ord_values <- function(x, lag, sums, n, w2, degree,
    isolated = NULL, star = FALSE) {
    x <- as.matrix(x)
    lag <- as.matrix(lag)
    stopifnot(identical(dim(x), dim(lag)), nrow(sums) == nrow(x),
        length(w2) == ncol(x), length(degree) == ncol(x))
    s1 <- sums$total_expr
    s2 <- sums$sumsq
    nr <- nrow(x)
    if (isTRUE(star)) {
        d <- rep(degree, each = nr)
        total <- x + d * lag            # sum over the cell and its neighbours
        W <- d + 1
        m <- s1 / n
        s <- sqrt(pmax(s2 / n - m * m, 0))
        G <- total / W / s1
        Z <- (total - W * m) / (s * sqrt((n * W - W * W) / (n - 1)))
    } else {
        m <- (s1 - x) / (n - 1)         # mean and sd of the other cells
        s <- sqrt(pmax((s2 - x * x) / (n - 1) - m * m, 0))
        G <- lag / (s1 - x)
        Z <- (lag - m) / (s * sqrt(rep(((n - 1) * w2 - 1) / (n - 2),
            each = nr)))
    }
    if (!is.null(isolated) && any(isolated)) {
        G[, isolated] <- NA_real_
        Z[, isolated] <- NA_real_
    }
    G[!is.finite(G)] <- NA_real_
    Z[!is.finite(Z)] <- NA_real_
    list(statistic = G, z = Z)
}

#' @title Local spatial autocorrelation from its building blocks
#' @name local_autocor_values
#' @description
#' Dispatches a [localAutoCorParam()] to [local_moran_values()] or
#' [local_getis_ord_values()], so a backend that works in windows of cells
#' needs one call for every local statistic.
#' @param param a [localAutoCorParam-class]
#' @inheritParams local_getis_ord_values
#' @param sums per-feature power sums over all `n` cells: `total_expr`,
#'   `sumsq`, `sum3`, `sum4`
#' @returns a list of two matrices shaped like `x`: `statistic` and `z`
#' @export
local_autocor_values <- function(param, x, lag, sums, n, w2, degree,
    isolated = NULL) {
    if (methods::is(param, "localMoranParam")) {
        local_moran_values(x, lag, sums, n = n, w2 = w2, isolated = isolated,
            variance = param$variance %null% "conditional")
    } else if (methods::is(param, "localGetisOrdParam")) {
        local_getis_ord_values(x, lag, sums, n = n, w2 = w2, degree = degree,
            isolated = isolated, star = identical(param$method, "gi*"))
    } else {
        stop("[local_autocor_values] unknown param class ", class(param)[1L],
            call. = FALSE)
    }
}

# runLocalAutoCor ####

#' @title Local spatial autocorrelation
#' @name runLocalAutoCor
#' @description
#' Computes a local spatial autocorrelation statistic for each cell and
#' feature over a spatial network -- local Moran's I (Anselin 1995), or
#' Getis-Ord Gi / Gi* (Getis and Ord 1992) -- with its z-score, and stores
#' both as expression values: `name` (the statistic) and `<name>_z`. Runs on
#' in-memory and GiottoDisk-backed objects. Plot a feature with
#' `spatFeatPlot2D(gobject, expression_values = "local_moran_z", feats = )`.
#' See [localAutoCorParam()] for the statistics.
#' **If you use it, please cite the original papers** (see
#' [localAutoCorParam()]).
#'
#' The result is dense: a feature that is zero in a cell still has a value
#' there. Choose the features: by default those with `moran.padj < 0.05`
#' from a stored [spatialAutoCor()] result, otherwise all features for
#' objects of up to 100,000 cells held in memory.
#' @param gobject a `giotto` object
#' @param method `"moran"`, `"gi"` or `"gi*"` (see [localAutoCorParam()])
#' @param spat_unit,feat_type spatial unit and feature type
#' @param feats features to compute
#' @param expression_values expression values to use
#' @param spatial_network_name spatial network to use; `NULL` uses the
#'   object's default network, and creates a Delaunay network when there is
#'   none
#' @inheritParams localAutoCorParam
#' @param name name of the expression values written (`name` and
#'   `<name>_z`); default `"local_moran"`, `"local_gi"` or `"local_gistar"`
#' @param return_gobject logical. Return the `giotto` object with the results;
#'   otherwise the list returned by [analyzeData()].
#' @param verbose verbosity
#' @returns the `giotto` object, or the result list
#' @references
#' Anselin, L. (1995). Local Indicators of Spatial Association -- LISA.
#' Geographical Analysis 27, 93-115. \doi{10.1111/j.1538-4632.1995.tb00338.x}
#'
#' Getis, A. and Ord, J. K. (1992). The Analysis of Spatial Association by
#' Use of Distance Statistics. Geographical Analysis 24, 189-206.
#' \doi{10.1111/j.1538-4632.1992.tb00261.x}
#' @examples
#' \dontrun{
#' g <- GiottoData::loadGiottoMini("visium")
#' g <- runLocalAutoCor(g, feats = c("Gfap", "Mbp"))
#' g <- runLocalAutoCor(g, method = "gi*", feats = c("Gfap", "Mbp"))
#' spatFeatPlot2D(g, expression_values = "local_gistar_z", feats = "Gfap")
#' }
#' @export
runLocalAutoCor <- function(gobject, method = c("moran", "gi", "gi*"),
    spat_unit = NULL, feat_type = NULL, feats = NULL,
    expression_values = "normalized", spatial_network_name = NULL,
    weighted = FALSE, variance = c("conditional", "total"), name = NULL,
    return_gobject = TRUE, verbose = NULL) {
    checkmate::assert_class(gobject, "giotto")
    method <- match.arg(method)
    param <- localAutoCorParam(method, weighted = weighted,
        variance = match.arg(variance))
    name <- name %null% c(moran = "local_moran", gi = "local_gi",
        "gi*" = "local_gistar")[[method]]
    checkmate::assert_string(name)
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject = gobject,
        spat_unit = spat_unit, feat_type = feat_type)

    res <- .local_autocor_run(gobject, param, spat_unit, feat_type, feats,
        expression_values, spatial_network_name, verbose)
    if (!isTRUE(return_gobject)) return(res)

    for (part in c("statistic", "z")) {
        nm <- if (part == "statistic") name else paste0(name, "_z")
        val <- res[[part]]
        ex <- if (inherits(val, "exprObj")) {
            objName(val) <- nm
            val
        } else {
            createExprObj(val, name = nm, spat_unit = spat_unit,
                feat_type = feat_type,
                provenance = attr(res, "provenance"))
        }
        gobject <- setExpression(gobject, ex, spat_unit = spat_unit,
            feat_type = feat_type, name = nm, verbose = FALSE)
    }
    update_giotto_params(gobject, description = paste0("_", name),
        attachments = list(param = param))
}

# Resolve inputs on a giotto object and run the param: the features, the
# network (the default one, or a new Delaunay network when there is none) and
# the expression values, passed on as a store when disk-backed.
.local_autocor_run <- function(gobject, param, spat_unit, feat_type, feats,
    expression_values, spatial_network_name, verbose) {
    ex <- getExpression(gobject, values = expression_values,
        spat_unit = spat_unit, feat_type = feat_type, output = "exprObj")
    expr <- ex[]
    feats <- .local_autocor_feats(gobject, spat_unit, feat_type, feats, expr)

    if (is.null(spatial_network_name) &&
        !nrow(objManifest(gobject, slots = "spatial_network",
            spat_unit = spat_unit, output = "data.table"))) {
        vmsg(.v = verbose, "no spatial network: creating a Delaunay network")
        gobject <- createSpatialNetwork(gobject, spat_unit = spat_unit,
            method = "Delaunay", verbose = FALSE)
    }
    net <- getSpatialNetwork(gobject, spat_unit = spat_unit,
        name = spatial_network_name, output = "spatialNetworkObj",
        verbose = FALSE)
    vmsg(.v = verbose, "local", param$method, "over spatial network",
        objName(net), "for", length(feats), "features")

    x <- if (inherits(expr, c("matrix", "Matrix"))) {
        expr[feats, , drop = FALSE]
    } else {
        expr[feats, ]
    }
    if (inherits(x, "dataStore") &&
        !methods::existsMethod("analyzeData",
            signature(class(x)[1L], class(param)[1L])) &&
        !methods::hasMethod("analyzeData",
            signature(class(x)[1L], class(param)[1L]))) {
        stop("[runLocalAutoCor] the expression values are disk-backed; ",
            "this needs a GiottoDisk version with this statistic.",
            call. = FALSE)
    }
    res <- analyzeData(x, param, network = net[])
    attr(res, "provenance") <- prov(ex)
    res
}

# The features to compute: the given ones, else those flagged by a stored
# global Moran's I, else all of them for in-memory objects up to 100k cells.
.local_autocor_feats <- function(gobject, spat_unit, feat_type, feats, expr) {
    all_feats <- rownames(expr)
    if (!is.null(feats)) {
        miss <- setdiff(feats, all_feats)
        if (length(miss) == length(feats)) {
            stop("[runLocalAutoCor] none of `feats` are features of the ",
                "expression values.", call. = FALSE)
        }
        if (length(miss)) {
            warning("[runLocalAutoCor] not features of the expression values: ",
                paste(utils::head(miss, 5), collapse = ", "), call. = FALSE)
        }
        return(intersect(feats, all_feats))
    }
    fm <- fDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
    if ("moran.padj" %in% names(fm)) {
        sel <- fm$feat_ID[!is.na(fm$moran.padj) & fm$moran.padj < 0.05]
        if (length(sel)) return(intersect(sel, all_feats))
    }
    if (inherits(expr, "dataStore") || ncol(expr) > 1e5) {
        stop("[runLocalAutoCor] local statistics are dense (one value per cell ",
            "and feature); give `feats`, or run spatialAutoCor() first to ",
            "use the features it finds.", call. = FALSE)
    }
    all_feats
}

# localAutoCorClusters ####

#' @title Clusters of local spatial autocorrelation
#' @name localAutoCorClusters
#' @description
#' Labels each cell for each feature from a stored [runLocalAutoCor()]
#' result, and adds the labels to the cell metadata as `<name>_cluster_<feat>`
#' (a factor), for maps with `spatPlot2D(cell_color = )`:
#'
#' * `"moran"` (a LISA cluster map): `"high-high"` and `"low-low"` (a cell
#'   like its neighbours, above or below the feature's mean), `"high-low"`
#'   and `"low-high"` (a cell unlike its neighbours), as the `pysal`
#'   quadrants of `spdep::localmoran()`.
#' * `"gi"`, `"gi*"`: `"hot spot"` (high values around the cell) and
#'   `"cold spot"` (low values).
#'
#' Cells whose z-score is not significant are `"not significant"`; cells
#' without neighbours are `NA`. Reads only the given features, so it runs on
#' disk-backed objects too.
#' @param gobject a `giotto` object with a [runLocalAutoCor()] result
#' @param feats features to label (at most 100)
#' @param method `"moran"`, `"gi"` or `"gi*"`: the statistic that was run
#' @param spat_unit,feat_type spatial unit and feature type
#' @param expression_values for `"moran"`, the expression values the
#'   statistic was computed on
#' @param name name of the stored result (default as in [runLocalAutoCor()])
#' @param alpha significance level of the two-sided p-values
#' @param adjust_method p-value adjustment across cells, per feature, passed
#'   to [stats::p.adjust()]; `"none"` (default) as usual for cluster maps
#' @param return_gobject logical. Return the `giotto` object with the labels
#'   in its cell metadata; otherwise a `data.table` with `cell_ID` and one
#'   column per feature.
#' @returns the `giotto` object, or the label table
#' @examples
#' \dontrun{
#' g <- GiottoData::loadGiottoMini("visium")
#' g <- runLocalAutoCor(g, feats = "Gfap")
#' g <- localAutoCorClusters(g, feats = "Gfap")
#' spatPlot2D(g, cell_color = "local_moran_cluster_Gfap")
#' }
#' @export
localAutoCorClusters <- function(gobject, feats, method = c("moran", "gi", "gi*"),
    spat_unit = NULL, feat_type = NULL, expression_values = "normalized",
    name = NULL, alpha = 0.05, adjust_method = "none", return_gobject = TRUE) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_character(feats, min.len = 1L, max.len = 100L)
    method <- match.arg(method)
    checkmate::assert_number(alpha, lower = 0, upper = 1)
    adjust_method <- match.arg(adjust_method, stats::p.adjust.methods)
    name <- name %null% c(moran = "local_moran", gi = "local_gi",
        "gi*" = "local_gistar")[[method]]
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject = gobject,
        spat_unit = spat_unit, feat_type = feat_type)
    rd <- function(values) {
        m <- getExpression(gobject, values = values, spat_unit = spat_unit,
            feat_type = feat_type, output = "exprObj")[]
        miss <- setdiff(feats, rownames(m))
        if (length(miss)) {
            stop("[localAutoCorClusters] not in the expression values '",
                values, "': ", paste(utils::head(miss, 5), collapse = ", "),
                call. = FALSE)
        }
        as.matrix(.read_expr_matrix(m, feats))[feats, , drop = FALSE]
    }
    z <- rd(paste0(name, "_z"))
    cells <- colnames(z)
    p <- 2 * stats::pnorm(-abs(z))
    if (adjust_method != "none") {
        p <- t(apply(p, 1L, stats::p.adjust, method = adjust_method))
    }
    sig <- !is.na(p) & p < alpha

    lab <- matrix(NA_character_, nrow(z), ncol(z), dimnames = dimnames(z))
    if (method == "moran") {
        stat <- rd(name)[, cells, drop = FALSE]
        x <- rd(expression_values)
        x <- x[, match(cells, colnames(x)), drop = FALSE]
        dev <- x - rowMeans(x)                    # the cell vs the mean
        nbr_high <- (stat > 0) == (dev > 0)       # neighbours' deviation > 0
        lab[] <- paste0(ifelse(dev > 0, "high", "low"), "-",
            ifelse(nbr_high & stat != 0, "high", "low"))
        lvls <- c("high-high", "low-low", "high-low", "low-high")
    } else {
        lab[] <- ifelse(z > 0, "hot spot", "cold spot")
        lvls <- c("hot spot", "cold spot")
    }
    lab[!sig] <- "not significant"
    lab[is.na(z)] <- NA_character_
    lvls <- c(lvls, "not significant")

    out <- data.table::data.table(cell_ID = cells)
    for (f in feats) {
        data.table::set(out, j = paste0(name, "_cluster_", f),
            value = factor(lab[f, ], levels = lvls))
    }
    if (!isTRUE(return_gobject)) return(out)
    addCellMetadata(gobject, spat_unit = spat_unit, feat_type = feat_type,
        new_metadata = out, by_column = TRUE, column_cell_ID = "cell_ID")
}
