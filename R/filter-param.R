#' @include filter.R
NULL

# ============================================================================
# Filter parameter class — extends GiottoClass::filterParam so the cell +
# feature mask computation goes through the filterData(x, param) S4
# dispatch. Distinct from processData (transforms data) and analyzeData
# (computes summary stats): filterData returns a selection
# (list(feats_keep, cells_keep) of character IDs). The mask APPLICATION
# step (subsetGiotto) stays in filterGiotto and is unchanged for in-memory
# backends.
# ============================================================================

# ---- Concrete --------------------------------------------------------------

#' @rdname process_param
#' @exportClass defaultFilterParam
setClass("defaultFilterParam", contains = "filterParam")

#' @rdname process_param
#' @exportClass varianceFilterParam
setClass("varianceFilterParam", contains = "filterParam")

#' @rdname process_param
#' @exportClass outlierFilterParam
setClass("outlierFilterParam", contains = "filterParam")


# ---- Factory ---------------------------------------------------------------

#' @rdname process_param
#' @title Filter parameter factory
#' @md
#' @description
#' Construct a `filterParam` carrying the cell + feature filter thresholds
#' used by [filterGiotto()]. `filterGiotto` builds this internally; direct
#' use is only needed when computing masks on a standalone matrix.
#'
#' Returns a `list(feats_keep, cells_keep)` of character ID vectors when
#' passed to [filterData()].
#'
#' `filterParam(method = "default")` is Giotto's two-stage detection filter
#' (`expression_threshold`, `feat_det_in_min_cells`,
#' `min_det_feats_per_cell`). `filterParam(method = "variance")` removes
#' features whose variance across cells is at most `min_var` (or undefined)
#' and keeps every cell; use it for continuous features such as image
#' embeddings, where detection thresholds do not apply.
#'
#' `filterParam(method = "outlier")` removes cells whose value is an outlier
#' and keeps every feature: per-cell QC for continuous measurements such as
#' image intensities and polygon shape (low DAPI, area, circularity,
#' segmentation detection probability). See the `outlier` section.
#'
#' @section outlier:
#' Parameters (through `...`):
#' * `values`: what to test, per cell. Feature names of the matrix being
#'   filtered (the `expression_values` of [filterGiotto()]), and/or
#'   [svkey()]s, which reach any per-cell value of the object: cell metadata
#'   (`svkey("area")`, from [addStatistics()]), or a feature of another
#'   feature type (`svkey("DAPI", feat_type = "protein")`). Several values
#'   are applied one after another, each on the cells the previous one kept.
#' * `combine`: `NULL` (default) or `"mean"`: test the per-cell mean of the
#'   `values` as one value instead (e.g. erythrocytes, which are bright on
#'   every channel at once: the mean of the scaled channels, `rule = "mad"`,
#'   `side = "upper"`, `nmads = 3.5`).
#' * `rule`: `"mad"` (default) removes values more than `nmads` scaled
#'   median absolute deviations ([stats::mad()]) from the median, on `side`
#'   `"lower"`, `"upper"` or `"both"` (default); `"percentile"` removes values
#'   below the `lower` and above the `upper` percentile (0-100; `NULL` skips
#'   that side; [stats::quantile()] type 7).
#' * `nmads`: numeric (default 3), `rule = "mad"`.
#' * `log`: logical (default `FALSE`). Test `log(value)`, e.g. for area,
#'   which is right-skewed.
#' * `by`: an [svkey()] of a per-cell grouping (e.g. a sample or core
#'   column): cut-offs are computed within each group.
#'
#' Cells with a missing value are removed. Using svkeys needs the object,
#' passed as `context` by [filterGiotto()].
#'
#' @param method `"default"`, `"variance"` or `"outlier"`, see Description.
#' @param expression_threshold numeric. A value `>= expression_threshold`
#'   counts as detected. Default `1`. `method = "default"` only.
#' @param feat_det_in_min_cells integer. Keep features detected in at least
#'   this many cells. Default `100`. `method = "default"` only.
#' @param min_det_feats_per_cell integer. Keep cells with at least this many
#'   detected features (counted only over kept features — Giotto's
#'   two-stage convention). Default `100`. `method = "default"` only.
#' @param min_var numeric. Keep features with a variance above this value.
#'   Default `0` keeps every feature that varies at all. `method =
#'   "variance"` only.
#' @param ... `method = "outlier"`: its parameters, see the `outlier`
#'   section.
#' @return A `defaultFilterParam`, `varianceFilterParam` or
#'   `outlierFilterParam` object.
#' @examples
#' p <- filterParam(expression_threshold = 1,
#'                   feat_det_in_min_cells = 5,
#'                   min_det_feats_per_cell = 3)
#'
#' # drop features that are constant across cells
#' m <- rbind(a = 1:3, b = c(2, 2, 2), c = c(0, 1, 0))
#' colnames(m) <- c("cell1", "cell2", "cell3")
#' filterData(m, filterParam("variance"))
#'
#' # remove cells with low DAPI (bottom 5%), then area outliers on the log
#' # scale (needs the object: svkey)
#' p_dapi <- filterParam("outlier", values = "DAPI", rule = "percentile",
#'     lower = 5)
#' p_area <- filterParam("outlier", values = svkey("area"), log = TRUE,
#'     nmads = 3)
#' @export
filterParam <- function(method = "default",
                         expression_threshold   = 1,
                         feat_det_in_min_cells  = 100,
                         min_det_feats_per_cell = 100,
                         min_var                = 0,
                         ...) {
    method <- match.arg(tolower(method), c("default", "variance", "outlier"))
    if (method == "outlier") return(.filter_param_outlier(...))
    cls <- switch(method,
        "default"  = "defaultFilterParam",
        "variance" = "varianceFilterParam")
    p <- new(cls, param = list(...))
    if (method == "variance") {
        checkmate::assert_number(min_var, lower = 0, finite = TRUE)
        p$min_var <- min_var
        return(p)
    }
    p$expression_threshold   <- p$expression_threshold   %null% expression_threshold
    p$feat_det_in_min_cells  <- p$feat_det_in_min_cells  %null% feat_det_in_min_cells
    p$min_det_feats_per_cell <- p$min_det_feats_per_cell %null% min_det_feats_per_cell
    p
}


# ---- Default method on allMatrix -------------------------------------------
# Body is the exact two-stage logic that lives inline in filterGiotto today,
# so dgCMatrix / Matrix / IterableMatrix backends produce bit-for-bit
# identical mask output before vs after the refactor.

#' @rdname filterData
setMethod("filterData",
    signature(x = "allMatrix", param = "filterParam"),
    function(x, param, ...) {
        thr   <- param$expression_threshold
        f_min <- param$feat_det_in_min_cells
        c_min <- param$min_det_feats_per_cell

        # 1. feature mask
        filter_index_feats <- rowSums_flex(x >= thr) >= f_min
        selected_feat_ids <- names(filter_index_feats[filter_index_feats == TRUE])

        # 2. cell mask (only on kept features)
        filter_index_cells <- colSums_flex(x[filter_index_feats, ] >= thr) >= c_min
        selected_cell_ids <- names(filter_index_cells[filter_index_cells == TRUE])

        list(feats_keep = selected_feat_ids,
             cells_keep = selected_cell_ids)
    }
)

#' @rdname filterData
setMethod("filterData",
    signature(x = "IterableMatrix", param = "filterParam"),
    function(x, param, ...) {
        thr   <- param$expression_threshold
        f_min <- param$feat_det_in_min_cells
        c_min <- param$min_det_feats_per_cell

        filter_index_feats <- rowSums_flex(x >= thr) >= f_min
        selected_feat_ids <- names(filter_index_feats[filter_index_feats == TRUE])

        filter_index_cells <- colSums_flex(x[filter_index_feats, ] >= thr) >= c_min
        selected_cell_ids <- names(filter_index_cells[filter_index_cells == TRUE])

        list(feats_keep = selected_feat_ids,
             cells_keep = selected_cell_ids)
    }
)


# ---- Variance filter --------------------------------------------------------
# Feature-only filter for continuous features (image embeddings, intensities)
# where detection thresholds do not apply. Features whose variance is
# undefined (NA values) are dropped too. All cells are kept.

#' @rdname filterData
setMethod("filterData",
    signature(x = "allMatrix", param = "varianceFilterParam"),
    function(x, param, ...) .filter_variance(x, param)
)

#' @rdname filterData
setMethod("filterData",
    signature(x = "IterableMatrix", param = "varianceFilterParam"),
    function(x, param, ...) .filter_variance(x, param)
)

.filter_variance <- function(x, param) {
    v <- .vars_flex(x, 1L)
    keep <- is.finite(v) & v > param$min_var
    list(feats_keep = rownames(x)[keep],
         cells_keep = colnames(x))
}


# ---- Outlier filter ---------------------------------------------------------
# Cell-only filter on per-cell values: rows of the matrix being filtered
# and/or svkeys (cell metadata, other feature types) resolved from the
# object passed as `context`. Several values apply one after another, each
# on the survivors of the last (the usual QC order); every feature is kept.

.filter_param_outlier <- function(values, rule = c("mad", "percentile"),
        side = c("both", "lower", "upper"), nmads = 3, lower = NULL,
        upper = NULL, log = FALSE, combine = NULL, by = NULL) {
    if (missing(values)) {
        stop("filterParam(\"outlier\"): `values` must be given (feature ",
            "names and/or svkeys).", call. = FALSE)
    }
    if (inherits(values, "svkey")) values <- list(values)
    if (!is.list(values)) values <- as.list(values)
    checkmate::assert_list(values, min.len = 1L)
    ok <- vapply(values, function(v) inherits(v, "svkey") ||
        checkmate::test_string(v, min.chars = 1L), logical(1L))
    if (!all(ok)) {
        stop("filterParam(\"outlier\"): `values` must be feature names ",
            "and/or svkeys.", call. = FALSE)
    }
    rule <- match.arg(rule)
    side <- match.arg(side)
    checkmate::assert_number(nmads, lower = 0, finite = TRUE)
    checkmate::assert_number(lower, lower = 0, upper = 100, null.ok = TRUE)
    checkmate::assert_number(upper, lower = 0, upper = 100, null.ok = TRUE)
    if (rule == "percentile" && is.null(lower) && is.null(upper)) {
        stop("filterParam(\"outlier\"): rule \"percentile\" needs ",
            "`lower` and/or `upper`.", call. = FALSE)
    }
    checkmate::assert_flag(log)
    if (!is.null(combine)) combine <- match.arg(combine, "mean")
    if (!is.null(by) && !inherits(by, "svkey")) {
        stop("filterParam(\"outlier\"): `by` must be an svkey.",
            call. = FALSE)
    }
    new("outlierFilterParam", param = list(values = values, rule = rule,
        side = side, nmads = nmads, lower = lower, upper = upper, log = log,
        combine = combine, by = by))
}

#' @rdname filterData
#' @param context `giotto` object to resolve [svkey()]s in the param from
#'   (`outlierFilterParam`); [filterGiotto()] passes it.
setMethod("filterData",
    signature(x = "allMatrix", param = "outlierFilterParam"),
    function(x, param, context = NULL, ...) {
        .filter_outlier(x, param, context)
    }
)

#' @rdname filterData
setMethod("filterData",
    signature(x = "IterableMatrix", param = "outlierFilterParam"),
    function(x, param, context = NULL, ...) {
        .filter_outlier(x, param, context)
    }
)

.filter_outlier <- function(x, param, context = NULL) {
    cells <- colnames(x)
    vals <- .outlier_values(x, param$values, cells, context)
    if (identical(param$combine, "mean")) {
        vals <- list(mean = rowMeans(do.call(cbind, vals)))
    }
    groups <- if (is.null(param$by)) {
        rep(1L, length(cells))
    } else {
        .outlier_svkey_values(param$by, cells, context)
    }
    keep <- rep(TRUE, length(cells))
    for (v in vals) {
        if (isTRUE(param$log)) v <- log(v)
        k <- which(keep)
        keep[k] <- .outlier_keep(v[k], groups[k], param)
    }
    list(feats_keep = rownames(x), cells_keep = cells[keep])
}

# per-cell values in the order of `cells`: one numeric vector per value
.outlier_values <- function(x, values, cells, context) {
    lapply(values, function(v) {
        if (inherits(v, "svkey")) {
            return(as.numeric(.outlier_svkey_values(v, cells, context)))
        }
        if (!v %in% rownames(x)) {
            stop("filterParam(\"outlier\"): feature '", v, "' not found; ",
                "use an svkey for a value outside this matrix.", call. = FALSE)
        }
        as.numeric(as.matrix(x[v, , drop = FALSE]))
    })
}

.outlier_svkey_values <- function(key, cells, context) {
    if (is.null(context)) {
        stop("filterParam(\"outlier\"): svkeys need the giotto object as ",
            "`context` (filterGiotto() passes it).", call. = FALSE)
    }
    dt <- key@get(context)
    dt[[2L]][match(cells, dt$cell_ID)]
}

# TRUE = keep. Missing values are removed; cut-offs within each group.
.outlier_keep <- function(v, groups, param) {
    keep <- !is.na(v)
    for (g in unique(groups)) {
        i <- which(groups == g & keep)
        if (length(i) == 0L) next
        keep[i] <- .outlier_keep_one(v[i], param)
    }
    keep
}

.outlier_keep_one <- function(v, param) {
    if (param$rule == "percentile") {
        keep <- rep(TRUE, length(v))
        if (!is.null(param$lower)) {
            keep <- keep & v >= stats::quantile(v, param$lower / 100)
        }
        if (!is.null(param$upper)) {
            keep <- keep & v <= stats::quantile(v, param$upper / 100)
        }
        return(keep)
    }
    med <- stats::median(v)
    s <- stats::mad(v)
    if (s < 1e-12) s <- stats::sd(v) + 1e-8 # (near-)constant majority
    if (is.na(s)) return(rep(TRUE, length(v))) # a single value
    z <- (v - med) / s
    switch(param$side,
        "both" = abs(z) <= param$nmads,
        "lower" = z >= -param$nmads,
        "upper" = z <= param$nmads
    )
}
