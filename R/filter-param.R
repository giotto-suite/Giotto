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
#' @param method `"default"` or `"variance"`, see Description.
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
#' @param ... reserved.
#' @return A `defaultFilterParam` or `varianceFilterParam` object.
#' @examples
#' p <- filterParam(expression_threshold = 1,
#'                   feat_det_in_min_cells = 5,
#'                   min_det_feats_per_cell = 3)
#'
#' # drop features that are constant across cells
#' m <- rbind(a = 1:3, b = c(2, 2, 2), c = c(0, 1, 0))
#' colnames(m) <- c("cell1", "cell2", "cell3")
#' GiottoGenerics::filterData(m, filterParam("variance"))
#' @export
filterParam <- function(method = "default",
                         expression_threshold   = 1,
                         feat_det_in_min_cells  = 100,
                         min_det_feats_per_cell = 100,
                         min_var                = 0,
                         ...) {
    method <- match.arg(tolower(method), c("default", "variance"))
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
