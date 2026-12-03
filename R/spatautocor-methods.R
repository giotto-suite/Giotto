#' @include spatautocor-param.R
NULL

# ============================================================================
# Spatial autocorrelation as compositions of building blocks:
#
#   [binSpect] processData(x, thresholdParam("binarize", <rule>))
#              analyzeData(x, edgeStatsParam(), network =)   (GiottoClass)
#              .moran_test / .geary_test / .joincount_test   (spatautocor-stats.R)
#
# Dispatching on ANY means whatever backend implements the two blocks -- a
# matrix, a GiottoDisk store -- gets every statistic, with no method of its
# own. The giotto method only resolves inputs and returns the table.
# ============================================================================

#' @rdname spatAutoCorParam
#' @param x data to test: a feature x cell matrix, an expression store, or a
#'   `giotto` object
#' @param param a [spatAutoCorParam-class]
#' @param network the spatial network matching `x`: for a matrix, a
#'   `data.frame` of `from`, `to` (cell IDs) and optionally `weight`, or an
#'   `igraph`; for a GiottoDisk store, its `parquetEdgeStore`
#' @param groups for `null = "covariate"` on a matrix or store: the cell
#'   grouping, one label per cell, named by cell ID
#' @returns `analyzeData()`: a `data.table` with one row per feature, ordered
#'   by decreasing `z`: `feats`, `statistic`, `expected`, `variance`, `z`,
#'   `p.value`, `adj.p.value`; binSpect adds `n_on` (cells called on) and
#'   `odds_ratio` (of the 2x2 table of edge types). On a `giotto` object it
#'   returns the same table; [spatialAutoCor()] writes it to the feature
#'   metadata.
#' @export
setMethod("analyzeData",
    signature(x = "ANY", param = "moranParam"),
    function(x, param, ..., network, groups = NULL) {
        .spat_autocor_any(x, param, network = network, groups = groups)
    }
)

# The same method for the other two engines. The methods sit on the engines,
# not on the spatAutoCorParam family, so an engine another package adds to the
# family never inherits Giotto's arithmetic.
#' @rdname spatAutoCorParam
#' @export
setMethod("analyzeData", signature(x = "ANY", param = "gearyParam"),
    function(x, param, ..., network, groups = NULL) {
        .spat_autocor_any(x, param, network = network, groups = groups)
    }
)

#' @rdname spatAutoCorParam
#' @export
setMethod("analyzeData", signature(x = "ANY", param = "binSpectParam"),
    function(x, param, ..., network, groups = NULL) {
        .spat_autocor_any(x, param, network = network, groups = groups)
    }
)

#' @rdname spatAutoCorParam
#' @param spat_unit,feat_type spatial unit and feature type
#' @param expression_values expression values to use
#' @param spatial_network_name name of the spatial network to use
#' @param feats optional feature IDs to test; `NULL` tests every feature.
#'   Each feature's statistic does not depend on the others, but the p-value
#'   adjustment counts only the features tested.
#' @export
setMethod("analyzeData",
    signature(x = "giotto", param = "moranParam"),
    function(x, param, ...,
    spat_unit = NULL, feat_type = NULL,
    expression_values = "normalized",
    spatial_network_name = "Delaunay_network",
    feats = NULL) {
        .spat_autocor_giotto(x, param, ..., spat_unit = spat_unit,
            feat_type = feat_type, expression_values = expression_values,
            spatial_network_name = spatial_network_name, feats = feats)
    }
)

#' @rdname spatAutoCorParam
#' @export
setMethod("analyzeData", signature(x = "giotto", param = "gearyParam"),
    function(x, param, ...,
    spat_unit = NULL, feat_type = NULL,
    expression_values = "normalized",
    spatial_network_name = "Delaunay_network",
    feats = NULL) {
        .spat_autocor_giotto(x, param, ..., spat_unit = spat_unit,
            feat_type = feat_type, expression_values = expression_values,
            spatial_network_name = spatial_network_name, feats = feats)
    }
)

#' @rdname spatAutoCorParam
#' @export
setMethod("analyzeData", signature(x = "giotto", param = "binSpectParam"),
    function(x, param, ...,
    spat_unit = NULL, feat_type = NULL,
    expression_values = "normalized",
    spatial_network_name = "Delaunay_network",
    feats = NULL) {
        .spat_autocor_giotto(x, param, ..., spat_unit = spat_unit,
            feat_type = feat_type, expression_values = expression_values,
            spatial_network_name = spatial_network_name, feats = feats)
    }
)

# The engine-level and giotto-level bodies, shared by the three engines.
.spat_autocor_any <- function(x, param, ..., network, groups = NULL) {
    covariate <- identical(param$null, "covariate")
    if (covariate && is.null(groups)) {
        stop("[spatial autocorrelation] null = \"covariate\" needs ",
            "`groups`, one per cell.", call. = FALSE)
    }
    if (is(param, "binSpectParam")) {
        x <- processData(x, thresholdParam("binarize",
            threshold = param$bin_method,
            percentage_rank = param$percentage_rank))
    }
    st <- analyzeData(x, edgeStatsParam(weighted = isTRUE(param$weighted)),
        network = network, groups = if (covariate) groups)
    .spat_autocor_finish(param, st)
}

.spat_autocor_giotto <- function(x, param, ...,
    spat_unit = NULL, feat_type = NULL,
    expression_values = "normalized",
    spatial_network_name = "Delaunay_network",
    feats = NULL) {
    if ("return_gobject" %in% ...names()) {
        stop("[analyzeData] on a giotto object the method returns the table; ",
            "use spatialAutoCor() to write it to the object.", call. = FALSE)
    }
    spat_unit <- set_default_spat_unit(gobject = x, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(
        gobject = x, spat_unit = spat_unit, feat_type = feat_type
    )
    expr <- getExpression(x,
        values = expression_values, spat_unit = spat_unit,
        feat_type = feat_type, output = "exprObj"
    )[]
    net <- getSpatialNetwork(x,
        spat_unit = spat_unit, name = spatial_network_name,
        output = "spatialNetworkObj", verbose = FALSE
    )[]
    groups <- if (identical(param$null, "covariate")) {
        .spat_autocor_groups(x, param, spat_unit, feat_type)
    }
    expr <- .spat_autocor_feats(expr, feats)
    analyzeData(expr, param, network = net, groups = groups)
}

# Write a spatAutoCor result table into the feature metadata as
# `<prefix>.z` (when the engine reports z), `<prefix>.p` and `<prefix>.padj`,
# plus `binSpect.pval` for binSpect. The prefix is the method name of Giotto's
# engines, or the class name without "Param" for an engine from another
# package (`nnsvg`). Used by the wrappers; the verb methods only return the
# table, with at least the family's columns.
.spat_autocor_store <- function(gobject, res, param, spat_unit, feat_type) {
    prefix <- param$method %null% sub("Param$", "", class(param)[[1L]])
    meta <- data.table::data.table(feats = res$feats)
    if ("z" %in% names(res)) meta[, (paste0(prefix, ".z")) := res$z]
    meta[, (paste0(prefix, ".p")) := res$p.value]
    meta[, (paste0(prefix, ".padj")) := res$adj.p.value]
    if (is(param, "binSpectParam")) meta[, "binSpect.pval" := res$adj.p.value]
    addFeatMetadata(gobject,
        spat_unit = spat_unit, feat_type = feat_type,
        new_metadata = meta, by_column = TRUE, column_feat_ID = "feats"
    )
}

# statistic for the param class, adjusted p-values, ordered by evidence
.spat_autocor_finish <- function(param, st) {
    z <- p.value <- NULL # NSE
    covariate <- identical(param$null, "covariate")
    res <- if (is(param, "moranParam")) {
        if (covariate) .moran_covariate_test(st) else .moran_test(st)
    } else if (is(param, "gearyParam")) {
        .geary_test(st)
    } else {
        if (covariate) .joincount_covariate_test(st) else .joincount_test(st)
    }
    res[, "adj.p.value" := stats::p.adjust(p.value,
        method = param$adjust_method %null% "fdr")]
    data.table::setorder(res, -z, na.last = TRUE)
    res[]
}

# Moran's I or Geary's C with analytic significance for a cells x features
# value table and an N x N spatial weight matrix, as spatialAutoCorGlobal()
# supplies them. Both statistics and their randomisation moments are unchanged
# by replacing W with its symmetric part (W + t(W)) / 2, which is what an
# undirected weighted edge list stands for, so the weight matrix becomes one
# and goes through the same blocks as everything else.
.spat_autocor_weights <- function(use_values, feats, weight_matrix, method) {
    vals <- if (inherits(use_values, "data.table")) {
        as.matrix(use_values[, feats, with = FALSE])
    } else {
        as.matrix(use_values[, feats, drop = FALSE])
    }
    N <- nrow(vals)
    ids <- as.character(seq_len(N))
    X <- Matrix::Matrix(t(vals), sparse = TRUE)
    dimnames(X) <- list(feats, ids)

    W <- methods::as(weight_matrix, "CsparseMatrix")
    if (any(Matrix::diag(W) != 0)) {
        warning("[spatial autocorrelation] the weight matrix has a nonzero ",
            "diagonal; self-weights are ignored.", call. = FALSE)
    }
    Ws <- Matrix::triu((W + Matrix::t(W)) / 2, k = 1L)
    el <- Matrix::summary(Ws)
    net <- data.frame(from = ids[el$i], to = ids[el$j], weight = el$x)

    st <- analyzeData(X, edgeStatsParam(weighted = TRUE), network = net)
    res <- if (identical(method, "moran")) .moran_test(st) else .geary_test(st)
    res
}

# binSpect(implementation = "fast"): the binSpectParam composition, through the
# giotto method. Takes binSpect's own arguments; the kmeans tuning arguments do
# not apply (the 2-means split is exact).
.binspect_fast <- function(gobject, spat_unit, feat_type, bin_method,
    expression_values, subset_feats, spatial_network_name,
    spatial_network_k, percentage_rank, adjust_method, return_gobject) {
    if (!is.null(spatial_network_k)) {
        stop("[binSpect] implementation = \"fast\" runs on one network; ",
            "build the kNN network and pass its spatial_network_name.",
            call. = FALSE)
    }
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(
        gobject = gobject, spat_unit = spat_unit, feat_type = feat_type
    )
    param <- spatAutoCorParam("binspect",
        bin_method = bin_method[1L],
        percentage_rank = percentage_rank,
        adjust_method = adjust_method)
    res <- analyzeData(gobject, param,
        spat_unit = spat_unit, feat_type = feat_type,
        expression_values = expression_values[1L],
        spatial_network_name = spatial_network_name,
        feats = subset_feats)
    if (!isTRUE(return_gobject)) return(res)
    .spat_autocor_store(gobject, res, param, spat_unit, feat_type)
}

# The rows of `expr` (a matrix or an expression store) for `feats`, in the
# store's order; NULL keeps them all.
.spat_autocor_feats <- function(expr, feats) {
    if (is.null(feats)) return(expr)
    pos <- which(rownames(expr) %in% feats)
    if (!length(pos)) {
        stop("[spatial autocorrelation] none of `feats` are features of ",
            "the expression values.", call. = FALSE)
    }
    if (inherits(expr, c("matrix", "Matrix"))) expr[pos, , drop = FALSE] else expr[pos, ]
}

# The cell grouping a covariate null conditions on, named by cell ID:
# library size (total raw counts) or a cell metadata column, a numeric one cut
# into `n_groups` quantile groups.
.spat_autocor_groups <- function(gobject, param, spat_unit, feat_type) {
    cv <- param$covariate %null% "libsize"
    if (identical(cv, "libsize")) {
        raw <- getExpression(gobject, values = "raw", spat_unit = spat_unit,
            feat_type = feat_type, output = "exprObj")[]
        cs <- analyzeData(raw, new("cellStatsParam", param = list()))
        v <- stats::setNames(cs$total_expr, cs$cells)
    } else {
        meta <- getCellMetadata(gobject, spat_unit = spat_unit,
            feat_type = feat_type, output = "data.table")
        if (!cv %in% names(meta)) {
            stop("[spatial autocorrelation] covariate \"", cv, "\" is ",
                "neither \"libsize\" nor a cell metadata column.",
                call. = FALSE)
        }
        v <- stats::setNames(meta[[cv]], meta$cell_ID)
    }
    if (!is.numeric(v)) return(v)
    br <- unique(stats::quantile(v, seq(0, 1, length.out = param$n_groups + 1L),
        names = FALSE))
    if (length(br) < 2L) return(stats::setNames(rep("all", length(v)), names(v)))
    stats::setNames(cut(v, br, include.lowest = TRUE, labels = FALSE), names(v))
}


#' @title Spatially autocorrelated features
#' @name spatialAutoCor
#' @description
#' Tests every feature of a `giotto` object for spatial autocorrelation over a
#' spatial network: Moran's I, Geary's C, or binSpect (the black-black join
#' count on binarized features, also available as `"joincount"`). Significance
#' is the closed-form randomisation null, or with `null = "covariate"` a null
#' conditioned on a cell grouping such as library size. Runs on in-memory and
#' GiottoDisk-backed objects alike; with GiottoKernels installed the edge
#' sums run in compiled code. See [spatAutoCorParam()] for the methods.
#' @param gobject a `giotto` object
#' @inheritParams spatAutoCorParam
#' @param spat_unit,feat_type spatial unit and feature type
#' @param expression_values expression values to use. `NULL` (default) uses
#'   `"normalized"` for `method`, and the engine's own default for `param`.
#' @param spatial_network_name name of the spatial network to use
#' @param param optional engine of the spatial autocorrelation family
#'   ([GiottoClass::spatAutoCorParam-class]), from any package, for example
#'   `GiottoConnect::nnsvgParam()`. When given, `method`, `null` and
#'   `covariate` are not used and `...` goes to the engine.
#' @param return_gobject logical. Add the results to the feature metadata
#'   (`<method>.z`, `<method>.p`, `<method>.padj`, plus `binSpect.pval` for
#'   binSpect) and return the `giotto` object; otherwise return the table.
#'   For an engine from `param`, the prefix is its class name without
#'   `Param` (`nnsvg.p`), and `.z` only when the engine reports `z`.
#' @param ... further settings passed to [spatAutoCorParam()]: `weighted`,
#'   `adjust_method`, `n_groups`, and for binSpect `bin_method` and
#'   `percentage_rank`. With `param`, settings for the engine's input (for
#'   nnSVG `spat_loc_name`, `covariates`).
#' @returns the `giotto` object, or with `return_gobject = FALSE` a
#'   `data.table` with one row per feature ordered by decreasing `z`:
#'   `feats`, `statistic`, `expected`, `variance`, `z`, `p.value`,
#'   `adj.p.value` (binSpect adds `n_on` and `odds_ratio`). An engine from
#'   `param` returns at least `feats`, `statistic`, `p.value` and
#'   `adj.p.value`, plus its own columns.
#' @seealso [spatAutoCorParam()], [binSpect()], and [spatialAutoCorGlobal()]
#'   for a custom spatial weight matrix
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' res <- spatialAutoCor(g, method = "moran", return_gobject = FALSE)
#' g <- spatialAutoCor(g, method = "joincount", null = "covariate")
#' \dontrun{
#' # an engine from another package of the same family, such as
#' # nnsvgParam() from GiottoConnect (library(GiottoConnect) first)
#' g <- spatialAutoCor(g, param = nnsvgParam(), feats = head(featIDs(g), 50))
#' }
#' @export
spatialAutoCor <- function(gobject,
    method = c("moran", "geary", "binspect", "joincount"),
    null = c("permutation", "covariate"),
    covariate = "libsize",
    spat_unit = NULL,
    feat_type = NULL,
    expression_values = NULL,
    spatial_network_name = "Delaunay_network",
    feats = NULL,
    param = NULL,
    return_gobject = TRUE,
    ...) {
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(
        gobject = gobject, spat_unit = spat_unit, feat_type = feat_type
    )
    if (is.null(param)) {
        param <- spatAutoCorParam(method = method, null = null,
            covariate = covariate, ...)
        res <- analyzeData(gobject, param,
            spat_unit = spat_unit, feat_type = feat_type,
            expression_values = expression_values %null% "normalized",
            spatial_network_name = spatial_network_name,
            feats = feats)
    } else {
        if (!methods::is(param, "spatAutoCorParam")) {
            stop("[spatialAutoCor] `param` must be a spatAutoCorParam engine ",
                "(see ?GiottoClass::`spatAutoCorParam-class`)", call. = FALSE)
        }
        m <- methods::selectMethod("analyzeData",
            c("giotto", class(param)[[1L]]), optional = TRUE)
        if (is.null(m)) {
            stop("[spatialAutoCor] ", class(param)[[1L]], " has no ",
                "analyzeData() method for a giotto object; run its own ",
                "wrapper (for example run<Tool>()).", call. = FALSE)
        }
        ignored <- c("method", "null", "covariate")[
            !c(missing(method), missing(null), missing(covariate))]
        if (length(ignored)) {
            message("[spatialAutoCor] `param` is given; ignoring ",
                paste0("`", ignored, "`", collapse = ", "), ".")
        }
        args <- list(gobject, param, spat_unit = spat_unit,
            feat_type = feat_type, spatial_network_name = spatial_network_name,
            feats = feats, ...)
        if (!is.null(expression_values)) {
            args$expression_values <- expression_values
        }
        res <- do.call(analyzeData, args)
    }
    if (!isTRUE(return_gobject)) return(res)
    gobject <- .spat_autocor_store(gobject, res, param, spat_unit, feat_type)
    update_giotto_params(gobject, description = "_spatial_autocor",
        attachments = list(param = param))
}
