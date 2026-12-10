#' @include normalize.R
NULL

# Image processing ####
#
# Pixel operations on images, as processParam methods (Giotto rules 1-2):
#
#   imageProcessParam(method, ...)      param factory, one class per method
#   asPixelOp(param, x)                 param -> tilework::pixelOp (the kernel)
#   processData(giottoLargeImage, p)    streams the op chain through
#                                       tilework::rasterApply() into a new
#                                       file-backed image (history recorded)
#   processImages(gobject, ...)         wrapper: read, process, store
#
# Existing pixel params (arcsinhNormParam, binarizeThreshParam,
# minmaxThreshParam) get asPixelOp() methods, so they stream too. A third
# party adds a method by defining a class that contains imageProcessParam and
# an asPixelOp() method for it.
#
# The kernels for af_subtract, select, percentile_stretch, gamma, gaussian,
# median, tophat and clahe are ported from the mifr prototype (drieslab),
# where they were validated against its Python reference pipeline; reinhard
# and deconvolve follow the nucleus-typing prototype.

# classes ####

#' @rdname image_process_param
#' @exportClass imageProcessParam
setClass("imageProcessParam", contains = c("VIRTUAL", "processParam"))

#' @rdname image_process_param
#' @exportClass afSubtractImageProcessParam
setClass("afSubtractImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass selectImageProcessParam
setClass("selectImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass percentileStretchImageProcessParam
setClass("percentileStretchImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass gammaImageProcessParam
setClass("gammaImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass gaussianImageProcessParam
setClass("gaussianImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass medianImageProcessParam
setClass("medianImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass tophatImageProcessParam
setClass("tophatImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass claheImageProcessParam
setClass("claheImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass reinhardImageProcessParam
setClass("reinhardImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass deconvolveImageProcessParam
setClass("deconvolveImageProcessParam", contains = "imageProcessParam")
#' @rdname image_process_param
#' @exportClass customImageProcessParam
setClass("customImageProcessParam", contains = "imageProcessParam")


# factory ####

#' @title Image processing parameters
#' @md
#' @name image_process_param
#' @description
#' Parameters for pixel operations on images, for use with
#' [processData()] on a `giottoLargeImage` or with [processImages()]. Each
#' method is a class; a list of params is applied in order as one fused pass
#' over the image (see [tilework::rasterApply()]): pixels are read once and
#' written once, in blocks, so memory does not depend on the image size and
#' results do not depend on the block size.
#'
#' Methods for multiplex immunofluorescence:
#' * `"af_subtract"`: autofluorescence subtraction,
#'   `marker - af * ratio`, clipped at 0. `af` names, per marker layer, the
#'   autofluorescence layer to subtract (`c(CD3 = "AF_TRITC")`); `ratio` is
#'   one number, a named number per marker, or `"exposure"` (the ratio of
#'   the `ExposureTime` columns of the image's channel table, see
#'   [GiottoClass::imageMetadata()]). `drop_af = TRUE` leaves the
#'   autofluorescence layers out of the output.
#' * `"select"`: keep (and order, and optionally rename) layers: `channels`,
#'   `names`.
#' * `"percentile_stretch"`: map each layer's `lower` percentile to 0 and its
#'   `upper` percentile to `out_max`, linearly, clipped. The percentiles are
#'   exact and global (one histogram pass over integer values `0..max`).
#' * `"gamma"`: `max * (v / max)^gamma`.
#' * `"gaussian"`: separable gaussian blur, `sigma` in pixels.
#' * `"median"`: median filter of half-width `radius`.
#' * `"tophat"`: background subtraction `v - opening(v)` with a square window
#'   of half-width `radius` (larger than the largest structure to keep). Cost
#'   does not depend on `radius`.
#' * `"clahe"`: contrast-limited adaptive histogram equalisation over a
#'   `tiles` grid, `clip_limit`, `nbins`; seamless (global region
#'   histograms, bilinear interpolation).
#'
#' Methods for brightfield (H&E) RGB images:
#' * `"reinhard"`: stain normalisation to a `target`: the CIE Lab mean and
#'   standard deviation of the tissue pixels (`min(R, G, B) < tissue_max`,
#'   on the 8-bit scale, default 220, and scaled to the image's value range)
#'   are matched to those of a reference image (a `giottoLargeImage`,
#'   `SpatRaster` or file) or to `list(mean = , sd = )` in Lab units, the
#'   reference sampled at `sample_size` pixels (default 1e6). Glass is left
#'   as it is.
#' * `"deconvolve"`: colour deconvolution (Ruifrok and Johnston 2001) into
#'   stain concentrations (optical density units). `stains` is `"HED"`
#'   (hematoxylin, eosin, DAB), `"HE"` (hematoxylin, eosin, residual) or a
#'   3 x 3 matrix with one stain's RGB optical density per row.
#'
#' Any method:
#' * `"custom"`: your own kernel `fun(v, ctx)` on a `pixels x layers` block
#'   (see [tilework::pixelOp()]), with `pad` and `stats` as there.
#' * `channels`: for `percentile_stretch`, `gamma`, `gaussian`, `median`,
#'   `tophat`, `clahe` and `custom`, the layer names to apply the op to;
#'   other layers pass through unchanged.
#'
#' `max`, where used, is the top of the value range; by default that of
#' [GiottoClass::imageValueRange()]: the image's bit depth range (`255` for
#' 8-bit, `65535` for 16-bit images), `1` for float images in `0..1`, or a
#' range set with `imageMetadata(x) <- list(value_range = )`. In a list of
#' params, an op after others takes the range those produce (`0..out_max`
#' after `percentile_stretch`, the arcsinh of the range after
#' `normParam("arcsinh")`, optical density after `deconvolve`).
#'
#' The existing pixel params [normParam()] `("arcsinh")` and
#' [thresholdParam()] `("binarize", "minmax")` stream the same way.
#' @param method character. The operation, see Description.
#' @param ... parameters of the operation, see Description.
#' @returns An `imageProcessParam` of the method's class.
#' @seealso [processImages()], [asPixelOp()]
#' @examples
#' # mIF: remove autofluorescence, then stretch contrast
#' p <- list(
#'     imageProcessParam("af_subtract",
#'         af = c(CD3 = "AF_TRITC", CD8 = "AF_Cy5"), drop_af = TRUE),
#'     imageProcessParam("percentile_stretch", lower = 1, upper = 99.8)
#' )
#'
#' # H&E: hematoxylin channel for nucleus segmentation
#' imageProcessParam("deconvolve", stains = "HED")
#' @export
imageProcessParam <- function(method = c("af_subtract", "select",
    "percentile_stretch", "gamma", "gaussian", "median", "tophat", "clahe",
    "reinhard", "deconvolve", "custom"), ...) {
    method <- match.arg(method)
    switch(method,
        "af_subtract" = .image_process_param_af_subtract(...),
        "select" = .image_process_param_select(...),
        "percentile_stretch" = .image_process_param_percentile_stretch(...),
        "gamma" = .image_process_param_gamma(...),
        "gaussian" = .image_process_param_gaussian(...),
        "median" = .image_process_param_median(...),
        "tophat" = .image_process_param_tophat(...),
        "clahe" = .image_process_param_clahe(...),
        "reinhard" = .image_process_param_reinhard(...),
        "deconvolve" = .image_process_param_deconvolve(...),
        "custom" = .image_process_param_custom(...)
    )
}

.image_process_param_af_subtract <- function(...) {
    p <- new("afSubtractImageProcessParam", param = list(...))
    checkmate::assert_character(p$af, min.len = 1L, any.missing = FALSE,
        names = "unique")
    p$ratio <- p$ratio %null% 1
    if (is.character(p$ratio)) {
        p$ratio <- match.arg(p$ratio, "exposure")
    } else {
        checkmate::assert_numeric(p$ratio, lower = 0, any.missing = FALSE,
            min.len = 1L)
        if (length(p$ratio) > 1L) {
            checkmate::assert_names(names(p$ratio),
                permutation.of = names(p$af))
        }
    }
    p$drop_af <- p$drop_af %null% FALSE
    checkmate::assert_flag(p$drop_af)
    p
}

.image_process_param_select <- function(...) {
    p <- new("selectImageProcessParam", param = list(...))
    checkmate::assert_character(p$channels, min.len = 1L, any.missing = FALSE)
    checkmate::assert_character(p$names, len = length(p$channels),
        null.ok = TRUE)
    p
}

.image_process_param_percentile_stretch <- function(...) {
    p <- new("percentileStretchImageProcessParam", param = list(...))
    p$lower <- p$lower %null% 1
    p$upper <- p$upper %null% 99.8
    checkmate::assert_number(p$lower, lower = 0, upper = 100)
    checkmate::assert_number(p$upper, lower = 0, upper = 100)
    if (p$lower >= p$upper) {
        stop("[imageProcessParam] percentile_stretch needs lower < upper",
            call. = FALSE)
    }
    checkmate::assert_number(p$max, lower = 1, null.ok = TRUE)
    checkmate::assert_number(p$out_max, lower = 0, null.ok = TRUE)
    .image_process_assert_channels(p)
}

.image_process_param_gamma <- function(...) {
    p <- new("gammaImageProcessParam", param = list(...))
    checkmate::assert_number(p$gamma, lower = 0, finite = TRUE)
    if (p$gamma <= 0) stop("[imageProcessParam] gamma must be > 0",
        call. = FALSE)
    checkmate::assert_number(p$max, lower = 1, null.ok = TRUE)
    .image_process_assert_channels(p)
}

.image_process_param_gaussian <- function(...) {
    p <- new("gaussianImageProcessParam", param = list(...))
    checkmate::assert_number(p$sigma, lower = 0, finite = TRUE)
    if (p$sigma <= 0) stop("[imageProcessParam] sigma must be > 0",
        call. = FALSE)
    p$truncate <- p$truncate %null% 3
    checkmate::assert_number(p$truncate, lower = 0.5)
    .image_process_assert_channels(p)
}

.image_process_param_median <- function(...) {
    p <- new("medianImageProcessParam", param = list(...))
    p$radius <- p$radius %null% 1L
    checkmate::assert_int(p$radius, lower = 1L)
    .image_process_assert_channels(p)
}

.image_process_param_tophat <- function(...) {
    p <- new("tophatImageProcessParam", param = list(...))
    checkmate::assert_int(p$radius, lower = 1L)
    .image_process_assert_channels(p)
}

.image_process_param_clahe <- function(...) {
    p <- new("claheImageProcessParam", param = list(...))
    p$tiles <- p$tiles %null% 8L
    p$clip_limit <- p$clip_limit %null% 0.01
    p$nbins <- p$nbins %null% 256L
    checkmate::assert_integerish(p$tiles, lower = 1L, min.len = 1L,
        max.len = 2L, any.missing = FALSE)
    checkmate::assert_number(p$clip_limit, lower = 0)
    checkmate::assert_int(p$nbins, lower = 2L)
    checkmate::assert_number(p$max, lower = 1, null.ok = TRUE)
    checkmate::assert_number(p$out_max, lower = 0, null.ok = TRUE)
    .image_process_assert_channels(p)
}

.image_process_param_reinhard <- function(...) {
    p <- new("reinhardImageProcessParam", param = list(...))
    if (is.null(p$target)) {
        stop("[imageProcessParam] reinhard needs a `target`: a reference ",
            "image or list(mean = , sd = ) in Lab units", call. = FALSE)
    }
    if (!inherits(p$target, c("giottoLargeImage", "SpatRaster")) &&
            !is.character(p$target)) {
        checkmate::assert_list(p$target)
        checkmate::assert_numeric(p$target$mean, len = 3L,
            any.missing = FALSE)
        checkmate::assert_numeric(p$target$sd, len = 3L, lower = 0,
            any.missing = FALSE)
    }
    p$tissue_max <- p$tissue_max %null% 220
    checkmate::assert_number(p$tissue_max, lower = 0, upper = 256)
    p$sample_size <- as.integer(p$sample_size %null% 1e6)
    checkmate::assert_int(p$sample_size, lower = 100L)
    p
}

.image_process_param_deconvolve <- function(...) {
    p <- new("deconvolveImageProcessParam", param = list(...))
    p$stains <- p$stains %null% "HED"
    if (is.character(p$stains)) {
        p$stains <- match.arg(p$stains, c("HED", "HE"))
    } else {
        checkmate::assert_matrix(p$stains, nrows = 3L, ncols = 3L,
            mode = "numeric", any.missing = FALSE)
    }
    checkmate::assert_number(p$max, lower = 1, null.ok = TRUE)
    p
}

.image_process_param_custom <- function(...) {
    p <- new("customImageProcessParam", param = list(...))
    checkmate::assert_function(p$fun, args = c("v", "ctx"))
    p$pad <- p$pad %null% 0L
    checkmate::assert_int(p$pad, lower = 0L)
    if (!is.null(p$stats)) {
        checkmate::assert_list(p$stats)
        checkmate::assert_function(p$stats$map)
        checkmate::assert_function(p$stats$reduce)
    }
    p$name <- p$name %null% "custom"
    checkmate::assert_string(p$name)
    .image_process_assert_channels(p)
}

.image_process_assert_channels <- function(p) {
    checkmate::assert_character(p$channels, min.len = 1L, any.missing = FALSE,
        null.ok = TRUE)
    p
}


# asPixelOp ####

#' @title Pixel operation of an image param
#' @md
#' @name asPixelOp
#' @description
#' The [tilework::pixelOp()] that carries out an image processing param.
#' [processData()] on a `giottoLargeImage` calls it for each param and runs
#' the ops as one fused pass with [tilework::rasterApply()]. Methods exist
#' for the [imageProcessParam()] classes and for the pixel params
#' `arcsinhNormParam`, `binarizeThreshParam` and `minmaxThreshParam`. To add
#' a method of your own, define a class containing `imageProcessParam` and
#' an `asPixelOp()` method for it.
#' @param param a processing param
#' @param x the image to be processed (`giottoLargeImage` or `SpatRaster`),
#'   for ops whose setup depends on it (value range, channel table, a
#'   threshold from its histogram).
#' @param ... additional params to pass. In an op chain, [processData()]
#'   passes `state`: the value range and integer-ness of what the ops before
#'   this one produce, which ops use instead of those of `x`.
#' @returns A [tilework::pixelOp()].
#' @examples
#' asPixelOp(imageProcessParam("gaussian", sigma = 2))
#' @export
setGeneric("asPixelOp", function(param, x = NULL, ...) {
    standardGeneric("asPixelOp")
})

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("ANY"), function(param, x = NULL, ...) {
    stop(wrap_txtf("No pixel operation for a param of class '%s'",
        class(param)[[1L]]), call. = FALSE)
})

# value state of an op chain ####
#
# The ops of a chain run one after the other on each block, so an op's setup
# (value range, histogram bins, integer-ness) must come from what the ops
# before it produce, not from the input image. The state of the values
# between two ops is a list:
#
#   range         c(min, max) the values can take (NULL: unknown)
#   integer       whole numbers, or values on an integer input's scale that
#                 an integer datatype stores with at most rounding (as
#                 af_subtract truncates, like mifr)
#   na            whether NA can occur (then the output is not integer:
#                 an integer file has no NA)
#   input_values  whether the values are still those of the input image
#   known         FALSE after an op without a pixelOpState() method
#
# .image_process() starts from .image_state(x), builds each op with
# asPixelOp(param, x, state = state) and moves on with
# pixelOpState(param, state, x); the last state sets the output datatype.

# state of the input image's values
.image_state <- function(x) {
    vr <- if (inherits(x, c("giottoLargeImage", "SpatRaster"))) {
        imageValueRange(x)
    }
    list(range = if (!is.null(vr)) as.numeric(vr),
        integer = isTRUE(attr(vr, "integer")), na = FALSE,
        input_values = TRUE, known = TRUE)
}

# Output value state of a param's pixel op, given the state of its input.
# The default (an op Giotto knows nothing about, as "custom"): the range is
# taken to be the input's, as before, but flagged as unknown, and the values
# are not integer (float output).
setGeneric("pixelOpState", function(param, state, x = NULL, ...) {
    standardGeneric("pixelOpState")
})

setMethod("pixelOpState", signature("ANY"),
    function(param, state, x = NULL, ...) {
        state$integer <- FALSE
        state$input_values <- FALSE
        state$known <- FALSE
        state
    }
)

# the value range an op sees, without the warning after an unknown op (the
# op's asPixelOp() gives it)
.state_range <- function(param, x, state) {
    .image_value_range(param, x, state, warn = FALSE)
}

# whether an op whose output tops out at `top` keeps an integer scale: it
# keeps the input's integer range, or rescales onto at least 8 bits of whole
# steps (out_max = 255 does, out_max = 1 does not)
.int_scale <- function(state, top) {
    isTRUE(state$integer) && top == round(top) &&
        (top == state$range[[2L]] || top >= 255)
}

# a new state for an op's output; an op restricted to `channels` passes the
# other layers through, so their range and type join the op's
.op_state <- function(param, state, range, integer = state$integer,
    na = state$na) {
    if (!is.null(param$channels)) {
        range <- range(c(state$range, range))
        integer <- integer && isTRUE(state$integer)
        na <- na || isTRUE(state$na)
    }
    state$range <- range
    state$integer <- isTRUE(integer)
    state$na <- isTRUE(na)
    state$input_values <- FALSE
    state
}

setMethod("pixelOpState", signature("selectImageProcessParam"),
    function(param, state, x = NULL, ...) state)

setMethod("pixelOpState", signature("afSubtractImageProcessParam"),
    function(param, state, x = NULL, ...) {
        vr <- .state_range(param, x, state)
        # marker - af * ratio, clipped at 0; a negative af adds
        top <- vr[[2L]]
        if (vr[[1L]] < 0) top <- top - vr[[1L]] * max(.af_ratio(param, x))
        .op_state(param, state, c(0, top))
    }
)

setMethod("pixelOpState", signature("percentileStretchImageProcessParam"),
    function(param, state, x = NULL, ...) {
        top <- param$out_max %null% .state_range(param, x, state)[[2L]]
        .op_state(param, state, c(0, top), .int_scale(state, top))
    }
)

setMethod("pixelOpState", signature("claheImageProcessParam"),
    function(param, state, x = NULL, ...) {
        top <- param$out_max %null% .state_range(param, x, state)[[2L]]
        .op_state(param, state, c(0, top), .int_scale(state, top))
    }
)

setMethod("pixelOpState", signature("gammaImageProcessParam"),
    function(param, state, x = NULL, ...) {
        top <- .state_range(param, x, state)[[2L]]
        .op_state(param, state, c(0, top), .int_scale(state, top))
    }
)

# smoothing: values stay within the input's range
for (.cls in c("gaussianImageProcessParam", "medianImageProcessParam",
    "reinhardImageProcessParam")) {
    setMethod("pixelOpState", .cls, function(param, state, x = NULL, ...) {
        .op_state(param, state, .state_range(param, x, state))
    })
}
rm(.cls)

setMethod("pixelOpState", signature("tophatImageProcessParam"),
    function(param, state, x = NULL, ...) {
        vr <- .state_range(param, x, state)
        # v - opening(v), the opening <= v
        .op_state(param, state, c(0, vr[[2L]] - vr[[1L]]))
    }
)

setMethod("pixelOpState", signature("deconvolveImageProcessParam"),
    function(param, state, x = NULL, ...) {
        # optical density per channel in [0, log10(255)], times the inverse
        # stain matrix
        inv <- solve(.stain_matrix(param$stains))
        od <- log10(255)
        .op_state(param, state, c(min(colSums(pmin(inv, 0)) * od),
            max(colSums(pmax(inv, 0)) * od)), integer = FALSE)
    }
)

setMethod("pixelOpState", signature("arcsinhNormParam"),
    function(param, state, x = NULL, ...) {
        vr <- .state_range(param, x, state)
        .op_state(param, state, asinh(vr / param$c), integer = FALSE)
    }
)

setMethod("pixelOpState", signature("binarizeThreshParam"),
    function(param, state, x = NULL, ...) {
        .op_state(param, state, c(0, 1), integer = TRUE)
    }
)

setMethod("pixelOpState", signature("minmaxThreshParam"),
    function(param, state, x = NULL, ...) {
        vr <- .state_range(param, x, state)
        lo <- min(max(vr[[1L]], param$lower), vr[[2L]])
        hi <- max(min(vr[[2L]], param$upper), lo)
        bounds <- c(param$lower, param$upper)
        bounds <- bounds[is.finite(bounds)]
        values <- param$values %null% TRUE
        # values = FALSE: values outside become NA
        .op_state(param, state, c(lo, hi),
            integer = isTRUE(state$integer) &&
                (!values || all(bounds == round(bounds))),
            na = !isTRUE(values) || isTRUE(state$na))
    }
)

# the papers, listed by objCitations()
setMethod("methodCitation", "reinhardImageProcessParam", function(x, ...) {
    utils::bibentry("Article",
        author = c("Erik Reinhard", "Michael Ashikhmin", "Bruce Gooch",
            "Peter Shirley"),
        title = "Color transfer between images",
        journal = "IEEE Computer Graphics and Applications", year = 2001,
        volume = 21, number = 5, pages = "34--41",
        doi = "10.1109/38.946629")
})

setMethod("methodCitation", "deconvolveImageProcessParam", function(x, ...) {
    utils::bibentry("Article",
        author = c("Arnout C. Ruifrok", "Dennis A. Johnston"),
        title = paste("Quantification of histochemical staining by color",
            "deconvolution"),
        journal = "Analytical and Quantitative Cytology and Histology",
        year = 2001, volume = 23, number = 4, pages = "291--299")
})

setMethod("methodCitation", "claheImageProcessParam", function(x, ...) {
    utils::bibentry("InCollection",
        author = "Karel Zuiderveld",
        title = "Contrast limited adaptive histogram equalization",
        booktitle = "Graphics Gems IV", publisher = "Academic Press",
        year = 1994, pages = "474--485")
})

.pixel_op <- function(...) {
    package_check("tilework", repository = "github:drieslab/tilework")
    tilework::pixelOp(...)
}

# restrict an op to `channels` when the param names some
.pixel_op_channels <- function(op, param) {
    if (is.null(param$channels)) return(op)
    tilework::pixelOpLayers(op, param$channels)
}

# Value range an op sees: that of the ops before it in a chain (`state`),
# else of the image, GiottoClass::imageValueRange() (metadata, the file's
# integer type, else the values); the param's `max` on top. Without either
# (asPixelOp(param) alone) `max` must be given.
.image_value_range <- function(param, x, state = NULL, warn = TRUE) {
    state <- state %null% .image_state(x)
    vr <- state$range
    if (!is.null(param$max)) {
        vr <- c(vr[1L] %null% 0, param$max)
    } else if (warn && !isTRUE(state$known)) {
        warning(wrap_txt("[processImages] the value range after an op",
            "without a pixelOpState() method (such as \"custom\") is taken",
            "to be the input's; give `max` if it is not"), call. = FALSE)
    }
    if (is.null(vr)) {
        stop(wrap_txt("[processImages] no image to take the value range",
            "from: give `max` or the image"), call. = FALSE)
    }
    vr
}

.image_value_max <- function(param, x, state = NULL) {
    .image_value_range(param, x, state)[[2L]]
}

# whether the values are integers (one histogram bin per value is exact)
.image_is_int <- function(x, state = NULL) {
    isTRUE((state %null% .image_state(x))$integer)
}

# image layer names of `x`
.image_layer_names <- function(x) {
    if (inherits(x, "giottoLargeImage")) return(names(x[]))
    if (inherits(x, "SpatRaster")) return(names(x))
    NULL
}

# af_subtract ratio per marker: given, or from the exposure times of the
# image's channel table
.af_ratio <- function(param, x) {
    af <- param$af
    ratio <- param$ratio
    if (identical(ratio, "exposure")) {
        if (!inherits(x, "giottoLargeImage")) {
            stop("[af_subtract] ratio = \"exposure\" needs the image",
                call. = FALSE)
        }
        ch <- imageMetadata(x)$channels
        if (!"ExposureTime" %in% names(ch)) {
            stop(wrap_txt("[af_subtract] ratio = \"exposure\" needs an",
                "ExposureTime column in the image's channel table",
                "(imageMetadata())"), call. = FALSE)
        }
        e <- stats::setNames(as.numeric(ch$ExposureTime), ch$name)
        ratio <- e[names(af)] / e[unname(af)]
        names(ratio) <- names(af)
        if (anyNA(ratio)) {
            stop("[af_subtract] missing exposure time for ",
                toString(names(af)[is.na(ratio)]), call. = FALSE)
        }
        return(ratio)
    }
    if (length(ratio) == 1L) {
        return(stats::setNames(rep(ratio, length(af)), names(af)))
    }
    ratio[names(af)]
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("afSubtractImageProcessParam"),
    function(param, x = NULL, ...) {
        af <- param$af
        ratio <- .af_ratio(param, x)
        .pixel_op("af_subtract",
            params = list(af = af, ratio = ratio, drop_af = param$drop_af),
            kernel = function(v, ctx) {
                p <- ctx$params
                nm <- ctx$names
                mi <- match(names(p$af), nm)
                ai <- match(unname(p$af), nm)
                if (anyNA(mi) || anyNA(ai)) {
                    stop("[af_subtract] layers not found: ",
                        toString(c(names(p$af)[is.na(mi)],
                            unname(p$af)[is.na(ai)])), call. = FALSE)
                }
                r <- unlist(p$ratio, use.names = FALSE)
                # integer pixels and whole-number ratios stay integer (the
                # result is the same; a double copy of the block is not made)
                int <- is.integer(v) && all(r == round(r)) &&
                    all(abs(r) <= 1e4)
                if (int) {
                    r <- as.integer(r)
                } else if (is.integer(v)) {
                    storage.mode(v) <- "double"
                }
                zero <- if (int) 0L else 0
                for (k in seq_along(mi)) {
                    v[, mi[k]] <- pmax(v[, mi[k]] - v[, ai[k]] * r[[k]], zero)
                }
                if (isTRUE(p$drop_af)) {
                    keep <- setdiff(seq_along(nm), unique(ai))
                    v <- v[, keep, drop = FALSE]
                    colnames(v) <- nm[keep]
                } else {
                    colnames(v) <- nm
                }
                v
            })
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("selectImageProcessParam"),
    function(param, x = NULL, ...) {
        .pixel_op("select",
            params = list(channels = param$channels, names = param$names),
            kernel = function(v, ctx) {
                p <- ctx$params
                i <- match(p$channels, ctx$names)
                if (anyNA(i)) {
                    stop("[select] layers not found: ",
                        toString(p$channels[is.na(i)]), call. = FALSE)
                }
                out <- v[, i, drop = FALSE]
                colnames(out) <- p$names %null% p$channels
                out
            })
    }
)

# Histogram bins over a value range: one bin per value for integer images
# (exact percentiles whatever the tiling) while that is at most `max_bins`
# bins, else `max_bins` equal bins. Values outside land in the end bins.
.hist_bins <- function(range, is_int, max_bins = 65536L) {
    lo <- range[[1L]]
    hi <- range[[2L]]
    if (is_int && hi - lo + 1 <= max_bins) {
        return(list(lo = lo, width = 1, n = as.integer(hi - lo + 1),
            int = TRUE))
    }
    list(lo = lo, width = (hi - lo) / max_bins, n = as.integer(max_bins),
        int = FALSE)
}

# 0-based bin of each value
.hist_bin <- function(v, b) {
    i <- if (b$int) round(v - b$lo) else floor((v - b$lo) / b$width)
    i <- pmin(pmax(i, 0), b$n - 1L)
    as.integer(i)
}

# value of 0-based bin `i`: the integer, or the bin's centre
.hist_value <- function(i, b) {
    b$lo + if (b$int) i else (i + 0.5) * b$width
}

# Per-layer histogram: the stats pass behind percentile ops, mergeable by
# addition.
.hist_stats <- function(bins) {
    force(bins)
    list(
        map = function(v, ctx) {
            vapply(seq_len(ncol(v)), function(k) {
                tabulate(.hist_bin(v[, k], bins) + 1L, nbins = bins$n)
            }, numeric(bins$n))
        },
        reduce = function(parts) Reduce(`+`, parts)
    )
}

# value at percentile `p` (0-100) of each layer of a histogram matrix
# (bins x layers): quantile(x, p / 100, type = 1)
.hist_percentile <- function(h, p, bins) {
    vapply(seq_len(ncol(h)), function(k) {
        cs <- cumsum(h[, k])
        target <- max(1, ceiling(p / 100 * cs[length(cs)]))
        .hist_value(which(cs >= target)[1L] - 1, bins)
    }, numeric(1L))
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("percentileStretchImageProcessParam"),
    function(param, x = NULL, state = NULL, ...) {
        vr <- .image_value_range(param, x, state)
        bins <- .hist_bins(vr, .image_is_int(x, state))
        op <- .pixel_op("percentile_stretch", stats = .hist_stats(bins),
            params = list(lower = param$lower, upper = param$upper,
                out_max = param$out_max %null% vr[[2L]], bins = bins),
            kernel = function(v, ctx) {
                p <- ctx$params
                lo <- .hist_percentile(ctx$stats, p$lower, p$bins)
                hi <- .hist_percentile(ctx$stats, p$upper, p$bins)
                span <- pmax(hi - lo, p$bins$width)
                out <- sweep(sweep(v, 2L, lo), 2L, span, "/")
                pmin(pmax(out, 0), 1) * p$out_max
            })
        .pixel_op_channels(op, param)
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("gammaImageProcessParam"),
    function(param, x = NULL, state = NULL, ...) {
        op <- .pixel_op("gamma",
            params = list(gamma = param$gamma,
                max = .image_value_max(param, x, state)),
            kernel = function(v, ctx) {
                p <- ctx$params
                p$max * (pmin(pmax(v, 0), p$max) / p$max)^p$gamma
            })
        .pixel_op_channels(op, param)
    }
)

# A block as a throwaway in-memory raster for terra's focal filters. Cells
# the window finds outside the block are skipped (na.rm): that only happens
# in the halo, as the op's pad is at least the window radius.
.focal_block <- function(v, ctx, ...) {
    r <- terra::rast(nrows = ctx$nrow, ncols = ctx$ncol, nlyrs = ncol(v),
        crs = "", extent = terra::ext(0, ctx$ncol, 0, ctx$nrow))
    terra::values(r) <- v
    for (args in list(...)) r <- do.call(terra::focal, c(list(r), args))
    out <- terra::values(r, mat = TRUE)
    colnames(out) <- colnames(v)
    out
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("gaussianImageProcessParam"),
    function(param, x = NULL, ...) {
        r <- as.integer(ceiling(param$truncate * param$sigma))
        w <- stats::dnorm(-r:r, sd = param$sigma)
        w <- w / sum(w)
        op <- .pixel_op("gaussian", shape = "neighbourhood", pad = r,
            params = list(sigma = param$sigma, weights = w),
            kernel = function(v, ctx) {
                # separable: a row pass then a column pass
                w <- ctx$params$weights
                .focal_block(v, ctx,
                    list(w = matrix(w, nrow = 1L), fun = "sum", na.rm = TRUE),
                    list(w = matrix(w, ncol = 1L), fun = "sum", na.rm = TRUE))
            })
        .pixel_op_channels(op, param)
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("medianImageProcessParam"),
    function(param, x = NULL, ...) {
        r <- as.integer(param$radius)
        op <- .pixel_op("median", shape = "neighbourhood", pad = r,
            params = list(radius = r),
            kernel = function(v, ctx) {
                .focal_block(v, ctx, list(w = 2L * ctx$params$radius + 1L,
                    fun = "median", na.rm = TRUE))
            })
        .pixel_op_channels(op, param)
    }
)

# Running minimum (or maximum) of half-width `r` down the columns of `m`
# (van Herk / Gil-Werman): prefix and suffix extremes within blocks of the
# window length, so the cost does not depend on `r`. Cells beyond the ends
# are ignored.
.run_min <- function(m, r, max = FALSE) {
    n <- nrow(m)
    k <- ncol(m)
    w <- 2L * r + 1L
    L <- ceiling((n + 2L * r) / w) * w
    cum <- if (max) MatrixGenerics::colCummaxs else MatrixGenerics::colCummins
    p <- matrix(if (max) -Inf else Inf, L, k)
    p[r + seq_len(n), ] <- m
    dim(p) <- c(w, L / w * k)
    g <- cum(p, useNames = FALSE)
    h <- cum(p, rows = w:1L, useNames = FALSE) # suffix extremes, reversed
    rm(p)
    dim(g) <- dim(h) <- c(L, k)
    i <- seq_len(n)
    hs <- h[(i - 1L) %/% w * w + w - (i - 1L) %% w, , drop = FALSE]
    rm(h)
    out <- g[i + w - 1L, , drop = FALSE]
    rm(g)
    if (max) pmax(out, hs) else pmin(out, hs)
}

# square-window opening (erosion, then dilation) of one layer held as a
# matrix whose columns are image rows
.opening <- function(x, r) {
    x <- .run_min(x, r)
    x <- t(x)
    x <- .run_min(x, r)
    x <- .run_min(x, r, max = TRUE)
    x <- t(x)
    .run_min(x, r, max = TRUE)
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("tophatImageProcessParam"),
    function(param, x = NULL, ...) {
        r <- as.integer(param$radius)
        # erosion then dilation: each needs `radius` of context
        op <- .pixel_op("tophat", shape = "neighbourhood", pad = 2L * r,
            params = list(radius = r), mem = 3,
            kernel = function(v, ctx) {
                out <- matrix(0, nrow(v), ncol(v),
                    dimnames = list(NULL, colnames(v)))
                for (k in seq_len(ncol(v))) {
                    m <- matrix(as.double(v[, k]), ctx$ncol, ctx$nrow)
                    out[, k] <- v[, k] -
                        as.vector(.opening(m, ctx$params$radius))
                }
                out
            })
        .pixel_op_channels(op, param)
    }
)

# CLAHE region grid along one axis: region of each index and interpolation
# between the two nearest region centres. Fixed in image coordinates, so
# every block sees the same grid.
.clahe_axis <- function(idx, n, k) {
    edges <- round(seq(0, n, length.out = k + 1L))
    centre <- (edges[-1L] + edges[-(k + 1L)]) / 2
    x <- idx - 0.5
    i <- findInterval(x, centre)
    lo <- pmax(i, 1L)
    hi <- pmin(i + 1L, k)
    w <- ifelse(lo == hi, 0, (x - centre[lo]) / (centre[hi] - centre[lo]))
    list(region = findInterval(x, edges, rightmost.closed = TRUE), lo = lo,
        hi = hi, w = w)
}

# 0-based CLAHE bin of each value: `nbins` equal bins over the value range
# (an integer range counts its top value as a whole step)
.clahe_bin <- function(v, p) {
    i <- floor((v - p$lo) / p$span * p$nbins)
    as.integer(pmin(pmax(i, 0), p$nbins - 1L))
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("claheImageProcessParam"),
    function(param, x = NULL, state = NULL, ...) {
        vr <- .image_value_range(param, x, state)
        span <- vr[[2L]] - vr[[1L]] + if (.image_is_int(x, state)) 1 else 0
        tiles <- rep_len(as.integer(param$tiles), 2L)
        nbins <- as.integer(param$nbins)
        nreg <- prod(tiles)
        stats <- list(
            map = function(v, ctx) {
                p <- ctx$params
                ry <- .clahe_axis(seq.int(ctx$r0, ctx$r1), ctx$H,
                    p$tiles[1L])$region
                rx <- .clahe_axis(seq.int(ctx$c0, ctx$c1), ctx$W,
                    p$tiles[2L])$region
                reg <- rep((ry - 1L) * p$tiles[2L], each = length(rx)) +
                    rep(rx, length(ry))
                base <- (reg - 1L) * p$nbins + 1L
                vapply(seq_len(ncol(v)), function(k) {
                    tabulate(base + .clahe_bin(v[, k], p),
                        nbins = p$nbins * nreg)
                }, numeric(p$nbins * nreg))
            },
            reduce = function(parts) Reduce(`+`, parts)
        )
        op <- .pixel_op("clahe", stats = stats,
            params = list(tiles = tiles, clip_limit = param$clip_limit,
                nbins = nbins, lo = vr[[1L]], span = span,
                out_max = param$out_max %null% vr[[2L]]),
            kernel = function(v, ctx) {
                p <- ctx$params
                rows <- pmin(pmax(ctx$r0 - ctx$pad + seq_len(ctx$nrow) - 1L,
                    1L), ctx$H)
                cols <- pmin(pmax(ctx$c0 - ctx$pad + seq_len(ctx$ncol) - 1L,
                    1L), ctx$W)
                ay <- .clahe_axis(rows, ctx$H, p$tiles[1L])
                ax <- .clahe_axis(cols, ctx$W, p$tiles[2L])
                nc <- length(cols)
                xlo <- (ax$lo - 1L) * p$nbins
                xhi <- (ax$hi - 1L) * p$nbins
                ylo <- (ay$lo - 1L) * p$tiles[2L] * p$nbins
                yhi <- (ay$hi - 1L) * p$tiles[2L] * p$nbins
                wx <- ax$w
                chunk <- max(1L, 2^18 %/% nc)
                out <- matrix(0, nrow(v), ncol(v),
                    dimnames = list(NULL, colnames(v)))
                for (k in seq_len(ncol(v))) {
                    h <- matrix(ctx$stats[, k], p$nbins)
                    n <- colSums(h)
                    lim <- pmax(1, p$clip_limit * n)
                    hc <- pmin(h, rep(lim, each = p$nbins))
                    hc <- hc + rep((n - colSums(hc)) / p$nbins,
                        each = p$nbins)
                    m <- MatrixGenerics::colCumsums(hc, useNames = FALSE)
                    m <- as.vector(sweep(m, 2L, pmax(n, 1), "/")) * p$out_max
                    for (rs in split(seq_along(rows),
                            (seq_along(rows) - 1L) %/% chunk)) {
                        j <- (rs[1L] - 1L) * nc + seq_len(length(rs) * nc)
                        b <- .clahe_bin(v[j, k], p) + 1L
                        yl <- rep(ylo[rs], each = nc) + b
                        yh <- rep(yhi[rs], each = nc) + b
                        xl <- rep(xlo, length(rs))
                        xh <- rep(xhi, length(rs))
                        wxx <- rep(wx, length(rs))
                        top <- m[yl + xl]
                        top <- top + wxx * (m[yl + xh] - top)
                        bot <- m[yh + xl]
                        bot <- bot + wxx * (m[yh + xh] - bot)
                        out[j, k] <- top + rep(ay$w[rs], each = nc) *
                            (bot - top)
                    }
                }
                out
            })
        .pixel_op_channels(op, param)
    }
)

# sRGB (0..max) <-> CIE Lab (D65), rows are pixels
.rgb_to_lab <- function(v, max = 255) {
    c <- v / max
    c <- ifelse(c > 0.04045, ((c + 0.055) / 1.055)^2.4, c / 12.92)
    m <- matrix(c(
        0.4124564, 0.3575761, 0.1804375,
        0.2126729, 0.7151522, 0.0721750,
        0.0193339, 0.1191920, 0.9503041
    ), 3L, byrow = TRUE)
    xyz <- c %*% t(m)
    xyz <- sweep(xyz, 2L, c(0.95047, 1, 1.08883), "/")
    f <- ifelse(xyz > 216 / 24389, xyz^(1 / 3), (24389 / 27 * xyz + 16) / 116)
    cbind(L = 116 * f[, 2L] - 16, a = 500 * (f[, 1L] - f[, 2L]),
        b = 200 * (f[, 2L] - f[, 3L]))
}

.lab_to_rgb <- function(lab, max = 255) {
    fy <- (lab[, 1L] + 16) / 116
    f <- cbind(fy + lab[, 2L] / 500, fy, fy - lab[, 3L] / 200)
    xyz <- ifelse(f^3 > 216 / 24389, f^3, (116 * f - 16) / (24389 / 27))
    xyz <- sweep(xyz, 2L, c(0.95047, 1, 1.08883), "*")
    m <- matrix(c(
        3.2404542, -1.5371385, -0.4985314,
        -0.9692660, 1.8760108, 0.0415560,
        0.0556434, -0.2040259, 1.0572252
    ), 3L, byrow = TRUE)
    c <- xyz %*% t(m)
    c <- pmin(pmax(c, 0), 1)
    c <- ifelse(c > 0.0031308, 1.055 * c^(1 / 2.4) - 0.055, 12.92 * c)
    c * max
}

# tissue pixels of an RGB block with values 0..max: not glass.
# `tissue_max` is on the 8-bit scale.
.he_tissue <- function(v, tissue_max, max = 255) {
    do.call(pmin, lapply(1:3, function(k) v[, k])) < tissue_max / 255 * max
}

# Lab mean / sd of the tissue pixels of an image, from a regular sample of
# `size` pixels. A file is read as any Giotto image (OME-TIFF, JPEG 2000).
.reinhard_target <- function(target, tissue_max, size = 1e6) {
    if (is.list(target) && !inherits(target, c("giottoLargeImage",
            "SpatRaster"))) {
        return(list(mean = as.numeric(target$mean),
            sd = as.numeric(target$sd)))
    }
    if (is.character(target)) {
        target <- createGiottoLargeImage(target, verbose = FALSE)
    }
    mx <- imageValueRange(target)[[2L]]
    r <- if (inherits(target, "giottoLargeImage")) target[] else target
    v <- as.matrix(terra::spatSample(r[[1:3]], size = size,
        method = "regular", na.rm = TRUE))
    lab <- .rgb_to_lab(v[.he_tissue(v, tissue_max, mx), , drop = FALSE], mx)
    list(mean = colMeans(lab), sd = apply(lab, 2L, stats::sd))
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("reinhardImageProcessParam"),
    function(param, x = NULL, state = NULL, ...) {
        tgt <- .reinhard_target(param$target, param$tissue_max,
            size = param$sample_size)
        .pixel_op("reinhard",
            params = list(target = tgt, tissue_max = param$tissue_max,
                max = .image_value_max(param, x, state)),
            stats = list(
                map = function(v, ctx) {
                    p <- ctx$params
                    tis <- .he_tissue(v, p$tissue_max, p$max)
                    lab <- .rgb_to_lab(v[tis, 1:3, drop = FALSE], p$max)
                    rbind(n = sum(tis), s = colSums(lab),
                        ss = colSums(lab^2))
                },
                reduce = function(parts) {
                    s <- Reduce(`+`, parts)
                    n <- s["n", 1L]
                    mu <- s["s", ] / n
                    list(mean = mu,
                        sd = sqrt(pmax(s["ss", ] / n - mu^2, 0) * n /
                            max(n - 1, 1)))
                }
            ),
            kernel = function(v, ctx) {
                p <- ctx$params
                if (ncol(v) < 3L) {
                    stop("[reinhard] needs an RGB image", call. = FALSE)
                }
                if (is.integer(v)) storage.mode(v) <- "double"
                tis <- which(.he_tissue(v, p$tissue_max, p$max))
                if (length(tis)) {
                    lab <- .rgb_to_lab(v[tis, 1:3, drop = FALSE], p$max)
                    lab <- sweep(lab, 2L, ctx$stats$mean)
                    lab <- sweep(lab, 2L, pmax(ctx$stats$sd, 1e-8), "/")
                    lab <- sweep(lab, 2L, p$target$sd, "*")
                    lab <- sweep(lab, 2L, p$target$mean, "+")
                    v[tis, 1:3] <- .lab_to_rgb(lab, p$max)
                }
                v
            })
    }
)

# stain optical density vectors (rows), unit length; Ruifrok & Johnston 2001
.stain_matrix <- function(stains) {
    if (is.matrix(stains)) {
        m <- stains
    } else {
        h <- c(0.65, 0.70, 0.29)
        e <- c(0.07, 0.99, 0.11)
        d <- c(0.27, 0.57, 0.78)
        m <- if (stains == "HED") rbind(h, e, d) else {
            r <- c(h[2] * e[3] - h[3] * e[2], h[3] * e[1] - h[1] * e[3],
                h[1] * e[2] - h[2] * e[1])
            rbind(h, e, abs(r))
        }
        rownames(m) <- switch(stains,
            HED = c("hematoxylin", "eosin", "dab"),
            HE = c("hematoxylin", "eosin", "residual"))
    }
    m <- m / sqrt(rowSums(m^2))
    if (is.null(rownames(m))) rownames(m) <- paste0("stain_", 1:3)
    m
}

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("deconvolveImageProcessParam"),
    function(param, x = NULL, state = NULL, ...) {
        m <- .stain_matrix(param$stains)
        .pixel_op("deconvolve",
            params = list(inv = solve(m), names = rownames(m),
                max = .image_value_max(param, x, state)),
            kernel = function(v, ctx) {
                p <- ctx$params
                if (ncol(v) < 3L) {
                    stop("[deconvolve] needs an RGB image", call. = FALSE)
                }
                # floor at one 8-bit step: OD at most log10(255)
                od <- -log10(pmax(v[, 1:3, drop = FALSE], p$max / 255) /
                    p$max)
                out <- od %*% p$inv
                colnames(out) <- p$names
                out
            })
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("customImageProcessParam"),
    function(param, x = NULL, ...) {
        op <- .pixel_op(param$name,
            shape = if (param$pad > 0L) "neighbourhood" else "pixel",
            pad = param$pad, stats = param$stats,
            params = param$params %null% list(),
            kernel = param$fun)
        .pixel_op_channels(op, param)
    }
)

# * existing pixel params ####

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("arcsinhNormParam"),
    function(param, x = NULL, ...) {
        .pixel_op("arcsinh", params = list(c = param$c),
            kernel = function(v, ctx) asinh(v / ctx$params$c))
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("binarizeThreshParam"),
    function(param, x = NULL, state = NULL, ...) {
        thr <- param$threshold
        if (is.null(thr) || identical(thr, "kmeans")) {
            # the threshold comes from the image's values: after ops that
            # change them it would not fit
            if (!is.null(state) && !isTRUE(state$input_values)) {
                stop(wrap_txt("[binarize] an automatic threshold is taken",
                    "from the input image; after other ops give a number"),
                    call. = FALSE)
            }
            r <- if (inherits(x, "giottoLargeImage")) x[] else x
            if (!inherits(r, "SpatRaster")) {
                stop("[binarize] an automatic threshold needs the image",
                    call. = FALSE)
            }
            thr <- .otsu(r)
        } else if (is.character(thr)) {
            stop("[binarize] a raster takes a number or \"kmeans\" (otsu) ",
                "as `threshold`.", call. = FALSE)
        }
        .pixel_op("binarize", params = list(threshold = thr),
            kernel = function(v, ctx) {
                out <- (sweep(v, 2L, rep_len(ctx$params$threshold, ncol(v)),
                    ">=")) * 1L
                colnames(out) <- ctx$names
                out
            })
    }
)

#' @rdname asPixelOp
#' @export
setMethod("asPixelOp", signature("minmaxThreshParam"),
    function(param, x = NULL, ...) {
        values <- param$values %null% TRUE
        .pixel_op("minmax",
            params = list(lower = param$lower, upper = param$upper,
                values = values),
            kernel = function(v, ctx) {
                p <- ctx$params
                if (isTRUE(p$values)) {
                    v[v < p$lower] <- p$lower
                    v[v > p$upper] <- p$upper
                } else {
                    v[v < p$lower | v > p$upper] <- NA
                }
                v
            })
    }
)


# processing images ####

# Whether every param has a pixel op (then the image streams through
# tilework); otherwise processData() keeps its in-memory path. A method for
# the param's class or a superclass counts; the ANY fallback does not.
.has_pixel_op <- function(params) {
    all(vapply(params, function(p) {
        any(vapply(methods::is(p), function(cl) {
            methods::existsMethod("asPixelOp", cl)
        }, logical(1L)))
    }, logical(1L)))
}

# Output datatype from the value state after the last op: the smallest
# integer type that holds an integer range, else "FLT4S" (also when NA can
# occur: an integer file has no NA)
.image_out_datatype <- function(state) {
    vr <- state$range
    if (!isTRUE(state$integer) || isTRUE(state$na) || length(vr) != 2L ||
            !all(is.finite(vr))) {
        return("FLT4S")
    }
    types <- list(INT1U = c(0, 255), INT2U = c(0, 65535),
        INT2S = c(-32768, 32767), INT4U = c(0, 2^32 - 1),
        INT4S = c(-2^31, 2^31 - 1))
    fits <- vapply(types, function(t) vr[[1L]] >= t[[1L]] &&
        vr[[2L]] <= t[[2L]], logical(1L))
    if (any(fits)) names(types)[fits][[1L]] else "FLT4S"
}

# compact stats for the history record: drop large ones (histograms)
.compact_stats <- function(stats) {
    lapply(stats, function(s) {
        if (is.null(s) || length(unlist(s)) > 1000L) NULL else s
    })
}

# Run `params` over image `x` as one fused pass and return the new
# file-backed image (same frame: extent and affine are kept).
.image_process <- function(x, params, name = NULL, filename = NULL,
    datatype = NULL, route = c("auto", "stream", "tiles"),
    tile_size = 1024L, memory_gb = getOption("giotto.image_memory_gb", 1),
    parallel_params = list(), stats = NULL, verbose = FALSE,
    out_dir = NULL) {
    package_check("tilework", repository = "github:drieslab/tilework")
    route <- match.arg(route)
    r <- x[]
    params_in <- params
    # a leading select is a read: only those layers are read from disk
    layers <- NULL
    if (inherits(params[[1L]], "selectImageProcessParam")) {
        layers <- params[[1L]]$channels
        miss <- setdiff(layers, names(r))
        if (length(miss)) {
            stop("[select] layers not found: ", toString(miss),
                call. = FALSE)
        }
        if (is.null(params[[1L]]$names) && length(params) > 1L) {
            params <- params[-1L]
        }
    }
    # each op is set up for the values the ops before it produce
    state <- .image_state(x)
    ops <- vector("list", length(params))
    for (k in seq_along(params)) {
        ops[[k]] <- asPixelOp(params[[k]], x = x, state = state)
        state <- pixelOpState(params[[k]], state, x = x)
    }
    name <- name %null% objName(x)
    if (is.null(filename)) {
        if (route == "auto") {
            # tilework decides (parallel workers, image size); ask it first
            # so the file gets the matching extension
            route <- tilework::rasterApply(r, ops, route = "auto",
                tile_size = tile_size, memory_gb = memory_gb,
                parallel_params = parallel_params, dry_run = TRUE)$route
        }
        dir <- out_dir %null% getOption("giotto.image_dir", tempdir())
        # one directory per image: a VRT's tiles sit beside it, and in the
        # project of a disk-backed object the directory is the artifact
        sub <- tempfile(pattern = paste0(name, "_"), tmpdir = dir)
        dir.create(sub, recursive = TRUE, showWarnings = FALSE)
        filename <- file.path(sub, paste0(name,
            if (route == "tiles") ".vrt" else ".tif"))
    }
    datatype <- datatype %null% .image_out_datatype(state)
    vmsg(.v = verbose, sprintf("processing image '%s' -> %s",
        objName(x), filename))
    res <- tilework::rasterApply(r, ops, filename = filename,
        layers = layers,
        route = route, datatype = datatype, tile_size = tile_size,
        memory_gb = memory_gb, parallel_params = parallel_params,
        stats = stats)

    out <- x
    out[] <- res$raster
    imageFile(out) <- filename
    objName(out) <- name
    md <- imageMetadata(x)
    # the channel table follows layers kept by name; new layers (stains,
    # renamed outputs) start a fresh one
    keep <- match(names(res$raster), md$channels$name)
    ch <- if (!anyNA(keep)) md$channels[keep, , drop = FALSE]
    record <- list(
        op = c(if (length(params_in) > length(params)) "select",
            vapply(ops, function(o) o$name, character(1L))),
        params = lapply(params_in, function(p) {
            pl <- p@param
            pl[!vapply(pl, function(e) is.function(e) ||
                inherits(e, c("giottoLargeImage", "SpatRaster")),
                logical(1L))]
        }),
        stats = .compact_stats(res$stats),
        input = imageFile(x) %null% "",
        output = filename,
        time = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    )
    imageMetadata(out) <- list(channels = ch, level = 0L,
        history = c(md$history, list(record)))
    out <- initialize(out)
    attr(out, "stats") <- res$stats
    out
}

# processData methods for images ####

#' @rdname processData
setMethod("processData",
    signature(x = "giottoLargeImage", param = "list"),
    function(x, param, name = NULL, ...) {
        if (length(param) && .has_pixel_op(param)) {
            return(.image_process(x, param, name = name, ...))
        }
        # params without a pixel op: in memory, as before
        x[] <- processData(x[], param)
        if (!is.null(name)) {
            objName(x) <- name
        }
        x
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "giottoLargeImage", param = "processParam"),
    function(x, param, name = NULL, ...) {
        processData(x, list(param), name = name, ...)
    }
)


# wrapper ####

#' @title Process images
#' @md
#' @name processImages
#' @description
#' Apply pixel operations to an image of a giotto object and store the
#' result as a new image. The operations ([imageProcessParam()], or the
#' pixel params of [normParam()] and [thresholdParam()]) run as one fused
#' pass over the image, out of core: each block of pixels is read once and
#' written once, so memory does not depend on the image size. The result is
#' a file-backed image in the same frame as the input (extent and affine
#' kept), with the processing recorded in its [GiottoClass::imageMetadata()]
#' history.
#' @param gobject giotto object
#' @param image_name character. Name of the image to process.
#' @param param an image processing param or a list of them, applied in
#'   order.
#' @param name character. Name of the new image. Default
#'   `"<image_name>_processed"`; use `image_name` to replace it.
#' @param filename character. Output file. Default a file in a new
#'   folder of [GiottoClass::imageOutputDir()]: for a disk-backed object
#'   its GiottoDisk project, where the image is registered and kept with
#'   the next snapshot, else `getOption("giotto.image_dir", tempdir())`. The
#'   file is a `.vrt` (one file per tile, divided among workers, beside it)
#'   when tilework chooses the tiles route (parallel workers, or an image
#'   too wide to stream within the memory budget), else one GeoTIFF (see
#'   the `route` of [tilework::rasterApply()]). A `.vrt` name always writes
#'   tiles.
#' @param datatype character. Output datatype (see [terra::writeRaster()]).
#'   Default from the value range and integer-ness after the last op: the
#'   smallest integer type that holds the range when the values stay
#'   integers (or on an integer input's scale, such as `percentile_stretch`
#'   with `out_max = 255`), else `"FLT4S"` (also when an op can produce
#'   `NA`, as `thresholdParam("minmax", values = FALSE)`).
#' @param parallel_params list. Parallel settings for `.vrt` output, see
#'   [tilework::parallel_params].
#' @param tile_size integer. Tile edge for `.vrt` output.
#' @section Options:
#' * `giotto.image_dir`: folder for processed images when no `filename`
#'   is given (default `tempdir()`, which is removed with the session; set
#'   it, or save the object, to keep the images).
#' * `giotto.image_memory_gb`: memory budget of a block of pixels in GB
#'   (default 1; see the `memory_gb` of [tilework::rasterApply()]).
#' @param stats optional list with the reduced statistics of each op from an
#'   earlier run (`attr(<image>, "stats")` of [processData()]), to process
#'   this image exactly like that one.
#' @param verbose be verbose
#' @param toplevel integer. Calling level for the object history.
#' @param ... additional params to pass to [processData()]
#' @returns The giotto object with the new image.
#' @seealso [imageProcessParam()], [asPixelOp()]
#' @examples
#' g <- GiottoData::loadGiottoMini("vizgen")
#' g <- processImages(g, "dapi_z0",
#'     param = imageProcessParam("tophat", radius = 20), name = "dapi_bg")
#' @export
processImages <- function(gobject, image_name, param, name = NULL,
    filename = NULL, datatype = NULL, parallel_params = list(),
    tile_size = 1024L, stats = NULL, verbose = NULL, toplevel = 1L, ...) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_string(image_name)
    if (methods::is(param, "processParam")) param <- list(param)
    checkmate::assert_list(param, min.len = 1L)
    name <- name %null% paste0(image_name, "_processed")
    img <- getGiottoImage(gobject, name = image_name)
    if (!inherits(img, "giottoLargeImage")) {
        stop("processImages: '", image_name, "' is not a giottoLargeImage",
            call. = FALSE)
    }
    if (!.has_pixel_op(param)) {
        stop(wrap_txt("processImages: every param needs a pixel op",
            "(see ?asPixelOp)"), call. = FALSE)
    }
    # a disk-backed object writes into its project (GiottoClass
    # imageOutputDir()); its next snapshot registers the image there
    out <- .image_process(img, param, name = name, filename = filename,
        datatype = datatype, parallel_params = parallel_params,
        tile_size = tile_size, stats = stats, verbose = verbose,
        out_dir = imageOutputDir(gobject), ...)
    attr(out, "stats") <- NULL
    gobject <- setGiotto(gobject, out, verbose = verbose)
    gobject <- update_giotto_params(gobject, description = "_process_image",
        toplevel = toplevel + 1L, attachments = list(param = param))
    gobject
}
