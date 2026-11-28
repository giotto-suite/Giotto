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
#   test     local_moran_values(): the statistic and its randomisation null
#
# The in-memory method is on a matrix. The combining step needs a cell's
# values and its lag together, so a disk backend adds its own method for its
# store, streaming the same blocks window by window (GiottoDisk).
# ============================================================================

# classes ####

#' @title Local spatial autocorrelation parameter classes
#' @name localAutoCorParam-class
#' @aliases localMoranParam-class
#' @description
#' Parameter classes for local spatial autocorrelation of features over a
#' spatial network: one value per cell and feature. `localMoranParam` is
#' local Moran's I. Both extend the virtual `localAutoCorParam`. Build them
#' with [localAutoCorParam()].
#' @exportClass localAutoCorParam
setClass("localAutoCorParam", contains = c("VIRTUAL", "analyzeParam"))

#' @rdname localAutoCorParam-class
#' @exportClass localMoranParam
setClass("localMoranParam", contains = "localAutoCorParam")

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
#'   low), negative values cells unlike them.
#'
#' Significance is the randomisation null in closed form, as
#' `spdep::localmoran()` computes it: `variance = "conditional"` (default,
#' spdep's default) holds the cell's own value fixed and permutes the others
#' (Sokal et al. 1998); `"total"` permutes all values (Anselin 1995). Cells
#' without neighbours get `NA`.
#' **If you use it, please cite the original papers** (see References).
#' @param method `"moran"`.
#' @param weighted logical. Weight neighbours by the network's `weight` column
#'   (in Giotto networks, the inverse distance) instead of equally.
#' @param variance `"conditional"` or `"total"`, the randomisation null.
#' @param ... additional named entries to attach to `@param`.
#' @returns A concrete `localAutoCorParam` subclass object.
#' @references
#' Anselin, L. (1995). Local Indicators of Spatial Association -- LISA.
#' Geographical Analysis 27, 93-115. \doi{10.1111/j.1538-4632.1995.tb00338.x}
#'
#' Sokal, R. R., Oden, N. L. and Thomson, B. A. (1998). Local Spatial
#' Autocorrelation in a Biological Model. Geographical Analysis 30, 331-354.
#' @seealso [runLocalMoran()], [spatAutoCorParam()] for global
#'   autocorrelation
#' @examples
#' localAutoCorParam("moran")
#' localAutoCorParam("moran", weighted = TRUE, variance = "total")
#' @export
localAutoCorParam <- function(method = "moran", weighted = FALSE,
    variance = c("conditional", "total"), ...) {
    method <- match.arg(method, "moran")
    checkmate::assert_flag(weighted)
    variance <- match.arg(variance)
    p <- new("localMoranParam", param = list(...))
    p$method <- method
    p$weighted <- weighted
    p$variance <- variance
    p
}

# analyzeData(allMatrix, localMoranParam) ####

#' @rdname localAutoCorParam
#' @param x a feature x cell matrix (dense or sparse)
#' @param param a [localAutoCorParam-class]
#' @param network the spatial network: an `igraph` or a `data.frame` with
#'   `from`, `to` (cell IDs) and, for `weighted = TRUE`, `weight`. Edges count in both
#'   directions; a pair listed twice keeps the mean of its weights.
#' @returns `analyzeData()`: a list of two feature x cell matrices with the
#'   dimnames of `x`, `statistic` (local Moran's I) and `z` (its z-score under
#'   the randomisation null; two-sided p-values are `2 * pnorm(-abs(z))`).
#' @export
setMethod("analyzeData",
    signature(x = "allMatrix", param = "localMoranParam"),
    function(x, param, ..., network) {
        cells <- colnames(x)
        if (is.null(cells) || is.null(rownames(x))) {
            stop("[local Moran] `x` needs feature and cell IDs as dimnames.",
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
        res <- local_moran_values(x, lag, st, n = length(cells), w2 = w2,
            isolated = isolated, variance = param$variance %null% "conditional")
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

# runLocalMoran ####

#' @title Local Moran's I
#' @name runLocalMoran
#' @description
#' Computes local Moran's I (Anselin 1995) for each cell and feature over a
#' spatial network, with its z-score under the randomisation null, and stores
#' both as expression values: `name` (the statistic) and `<name>_z`.
#' Runs on in-memory and GiottoDisk-backed objects. Plot a feature with
#' `spatFeatPlot2D(gobject, expression_values = "local_moran", feats = )`.
#' **If you use it, please cite the original papers** (see
#' [localAutoCorParam()]).
#'
#' The result is dense: a feature that is zero in a cell still has a local
#' Moran's I there. Choose the features: by default those with
#' `moran.padj < 0.05` from a stored [spatialAutoCor()] result, otherwise all
#' features for objects of up to 100,000 cells held in memory.
#' @param gobject a `giotto` object
#' @param spat_unit,feat_type spatial unit and feature type
#' @param feats features to compute
#' @param expression_values expression values to use
#' @param spatial_network_name spatial network to use; `NULL` uses the
#'   object's default network, and creates a Delaunay network when there is
#'   none
#' @inheritParams localAutoCorParam
#' @param name name of the expression values written (`name` and
#'   `<name>_z`)
#' @param return_gobject logical. Return the `giotto` object with the results;
#'   otherwise the list returned by [analyzeData()].
#' @param verbose verbosity
#' @returns the `giotto` object, or the result list
#' @references
#' Anselin, L. (1995). Local Indicators of Spatial Association -- LISA.
#' Geographical Analysis 27, 93-115. \doi{10.1111/j.1538-4632.1995.tb00338.x}
#' @examples
#' \dontrun{
#' g <- GiottoData::loadGiottoMini("visium")
#' g <- runLocalMoran(g, feats = c("Gfap", "Mbp"))
#' spatFeatPlot2D(g, expression_values = "local_moran", feats = "Gfap")
#' }
#' @export
runLocalMoran <- function(gobject, spat_unit = NULL, feat_type = NULL,
    feats = NULL, expression_values = "normalized",
    spatial_network_name = NULL, weighted = FALSE,
    variance = c("conditional", "total"), name = "local_moran",
    return_gobject = TRUE, verbose = NULL) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_string(name)
    param <- localAutoCorParam("moran", weighted = weighted,
        variance = match.arg(variance))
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
    update_giotto_params(gobject, description = "_local_moran",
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
        !length(list_spatial_networks_names(gobject, spat_unit = spat_unit))) {
        vmsg(.v = verbose, "no spatial network: creating a Delaunay network")
        gobject <- createSpatialNetwork(gobject, spat_unit = spat_unit,
            method = "Delaunay", verbose = FALSE)
    }
    net <- getSpatialNetwork(gobject, spat_unit = spat_unit,
        name = spatial_network_name, output = "spatialNetworkObj",
        verbose = FALSE)
    vmsg(.v = verbose, "local Moran's I over spatial network", objName(net),
        "for", length(feats), "features")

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
        stop("[runLocalMoran] the expression values are disk-backed; ",
            "this needs a GiottoDisk version with local Moran's I.",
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
            stop("[runLocalMoran] none of `feats` are features of the ",
                "expression values.", call. = FALSE)
        }
        if (length(miss)) {
            warning("[runLocalMoran] not features of the expression values: ",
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
        stop("[runLocalMoran] local Moran's I is dense (one value per cell ",
            "and feature); give `feats`, or run spatialAutoCor() first to ",
            "use the features it finds.", call. = FALSE)
    }
    all_feats
}
