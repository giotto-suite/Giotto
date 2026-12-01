# imageFeatParam ####
#
# Image features as an `analyzeData` verb, following the other method
# families (icf-param.R, enrich-param.R): a VIRTUAL parent under
# `analyzeParam`, one concrete class per method (and per engine for tile
# models), a factory, and `analyzeData` methods at two levels:
#
#   plain data   analyzeData(<giottoLargeImage>, <intensity|tile param>,
#                            polygons = <giottoPolygon>)
#                analyzeData(<giottoPolygon | SpatVector>, <morphology param>)
#                -> polygons x features matrix (rows = poly_ID), with the
#                   recipe as attribute "recipe"
#   giotto       analyzeData(<giotto>, <imageFeatParam>, spat_unit, image_name)
#                reads the polygons and image with accessors and calls the
#                plain-data method
#
# The wrappers (image-features.R) only build the param, call the verb and
# write the result. The building blocks come from elsewhere and are not
# duplicated here:
#   intensity   GiottoClass::calculateOverlap() (exactextractr; coverage
#               weighted; reads giottoAffineImage through its transform)
#   tiles       GiottoClass::imageTilePlan() + tilework (window reads, masks,
#               tile cutting)
#   resolution  GiottoClass::pixelSize()
#   shape       terra polygon geometry

#' @title Image feature params
#' @name image_feat_param
#' @description
#' Parameter objects for per-polygon image features through [analyzeData()].
#' Use them through [calculateImageFeatures()] and its specific wrappers
#' ([calculateImageIntensity()], [calculateMorphology()],
#' [calculateImageEmbedding()]), or pass one to [analyzeData()] with a
#' `giotto` object, or with an image and polygons directly.
#' @param method character. `"intensity"`, `"morphology"`, `"uni2"` or
#'   `"custom"`.
#' @param ... method-specific parameters; see Details.
#' @details
#' intensity (`intensityImageFeatParam`):
#' \describe{
#'   \item{`channels`}{image layers (names or indices); `NULL` (default) =
#'     all.}
#'   \item{`fun`}{statistic per polygon and channel, as for
#'     `exactextractr::exact_extract()` (default `"mean"`, weighted by the
#'     fraction of each pixel the polygon covers). One statistic per call.}
#' }
#' morphology (`morphologyImageFeatParam`): no parameters. Area, perimeter,
#' circularity (\eqn{4 \pi A / P^2}) and elongation (square root of the ratio
#' of the eigenvalues of the vertex covariance), in the polygons' units.
#'
#' tile models (`uni2TileImageFeatParam`, `customTileImageFeatParam`):
#' \describe{
#'   \item{`tile_um`}{side of the square tile centred on each polygon, in the
#'     polygons' units (default 112).}
#'   \item{`channels`}{image layers; `NULL` (default) = the image as RGB (a
#'     single channel is repeated, only the first three of more are used).}
#'   \item{`batch_size`}{tiles per call of the model (default 64).}
#'   \item{`block_px`}{tiles are cut from windows of about this many image
#'     pixels square, read once each (default 2048).}
#'   \item{`fun`}{custom only: `function(tiles, masks, um_per_px, polys)`
#'     returning a polygons x features matrix. `tiles` is an array polygons
#'     x pixels x pixels x channels (RGB 0-255, white outside the image, for
#'     `channels = NULL`), `masks` a logical array polygons x pixels x
#'     pixels, `polys` the batch's polygons (`SpatVector`).}
#'   \item{`python_env`}{uni2 only: the Python to use, as for
#'     [doStardistSegmentation()]. The model is UNI2-h
#'     (`hf-hub:MahmoodLab/UNI2-h`, gated on Hugging Face), with `torch`,
#'     `timm` and `Pillow`.}
#' }
#' @returns an `imageFeatParam`-inheriting object
#' @examples
#' p <- imageFeatParam("intensity", channels = c("DAPI", "CD3"))
#' p$channels
#' imageFeatParam("uni2", tile_um = 56)
#' @seealso [calculateImageFeatures()], [analyze_param]
#' @md
NULL

#' @rdname image_feat_param
#' @exportClass imageFeatParam
setClass("imageFeatParam", contains = c("VIRTUAL", "analyzeParam"))

#' @rdname image_feat_param
#' @exportClass intensityImageFeatParam
setClass("intensityImageFeatParam", contains = "imageFeatParam")

#' @rdname image_feat_param
#' @exportClass morphologyImageFeatParam
setClass("morphologyImageFeatParam", contains = "imageFeatParam")

#' @rdname image_feat_param
#' @exportClass tileImageFeatParam
setClass("tileImageFeatParam", contains = c("VIRTUAL", "imageFeatParam"))

#' @rdname image_feat_param
#' @exportClass uni2TileImageFeatParam
setClass("uni2TileImageFeatParam", contains = "tileImageFeatParam")

#' @rdname image_feat_param
#' @exportClass customTileImageFeatParam
setClass("customTileImageFeatParam", contains = "tileImageFeatParam")

# param factory ####
#' @rdname image_feat_param
#' @export
imageFeatParam <- function(method = c("intensity", "morphology", "uni2",
        "custom"), ...) {
    method <- match.arg(tolower(method), c("intensity", "morphology", "uni2",
        "custom"))
    switch(method,
        "intensity" = .image_feat_param_intensity(...),
        "morphology" = .image_feat_param_morphology(...),
        "uni2" = .image_feat_param_uni2(...),
        "custom" = .image_feat_param_custom(...)
    )
}

.image_feat_param_intensity <- function(...) {
    p <- new("intensityImageFeatParam", param = list(...))
    p$fun <- p$fun %null% "mean"
    checkmate::assert_character(p$fun, len = 1L)
    .image_feat_assert_channels(p$channels)
    p
}

.image_feat_param_morphology <- function(...) {
    new("morphologyImageFeatParam", param = list(...))
}

# shared tile settings
.image_feat_param_tile <- function(p) {
    p$tile_um <- as.numeric(p$tile_um %null% 112)
    p$batch_size <- as.integer(p$batch_size %null% 64L)
    p$block_px <- as.integer(p$block_px %null% 2048L)
    checkmate::assert_number(p$tile_um, lower = 0)
    checkmate::assert_int(p$batch_size, lower = 1L)
    checkmate::assert_int(p$block_px, lower = 1L)
    .image_feat_assert_channels(p$channels)
    p
}

.image_feat_param_uni2 <- function(...) {
    p <- new("uni2TileImageFeatParam", param = list(...))
    .image_feat_param_tile(p)
}

.image_feat_param_custom <- function(...) {
    p <- new("customTileImageFeatParam", param = list(...))
    if (!is.function(p$fun)) {
        stop("[imageFeatParam] method 'custom' needs `fun`, a function of ",
            "(tiles, masks, um_per_px, polys).", call. = FALSE)
    }
    .image_feat_param_tile(p)
}

.image_feat_assert_channels <- function(channels) {
    if (is.null(channels)) return(invisible())
    if (!(is.character(channels) || checkmate::test_integerish(channels,
            lower = 1L)) || anyNA(channels) || length(channels) == 0L) {
        stop("[imageFeatParam] `channels` must be layer names or indices.",
            call. = FALSE)
    }
    invisible()
}

# the method's name, used for feature types and recipes
.image_feat_method <- function(param) {
    if (methods::is(param, "intensityImageFeatParam")) return("intensity")
    if (methods::is(param, "morphologyImageFeatParam")) return("morphology")
    if (methods::is(param, "uni2TileImageFeatParam")) return("uni2")
    if (methods::is(param, "customTileImageFeatParam")) return("custom")
    class(param)[[1L]]
}

# the paper, shown once per session and listed by objCitations()
setMethod("methodCitation", "uni2TileImageFeatParam", function(x, ...) {
    utils::bibentry(
        bibtype = "Article",
        title = paste("Towards a general-purpose foundation model for",
            "computational pathology"),
        author = c(utils::person("Richard J.", "Chen"),
            utils::person("Tong", "Ding"), utils::person("Ming Y.", "Lu"),
            utils::person("Faisal", "Mahmood")),
        journal = "Nature Medicine",
        year = "2024",
        volume = "30",
        pages = "850--862",
        doi = "10.1038/s41591-024-02857-3"
    )
})


# analyzeData(<image>, intensityImageFeatParam) ####
#' @title Image features of polygons: the analyzeData methods
#' @name image_feat_methods
#' @description
#' The [analyzeData()] methods behind [calculateImageFeatures()]. On plain
#' data they take an image (`giottoLargeImage` or `giottoAffineImage`) and
#' polygons and return a polygons x features matrix (row names are polygon
#' IDs; how it was made is in `attr(, "recipe")`). On a `giotto` object they
#' read the polygons of `spat_unit` and the image `image_name` first.
#' @param x a `giottoLargeImage` (incl. `giottoAffineImage`), a
#'   `giottoPolygon` or `SpatVector` (morphology), or a `giotto` object
#' @param param an [image_feat_param] object
#' @param polygons `giottoPolygon` (or polygon `SpatVector` with a
#'   `poly_ID` column) in the object's frame
#' @param verbose be verbose
#' @param ... ignored
#' @returns numeric matrix, polygons x features
#' @examples
#' r <- terra::rast(nrows = 50, ncols = 50, nlyrs = 2, vals = runif(5000),
#'     ext = c(0, 50, 0, 50))
#' names(r) <- c("DAPI", "CD3")
#' img <- createGiottoLargeImage(r, use_rast_ext = TRUE, verbose = FALSE)
#' polys <- createGiottoPolygon(terra::buffer(terra::vect(
#'     cbind(c(10, 30), c(20, 35)), atts = data.frame(poly_ID = c("a", "b"))),
#'     4), verbose = FALSE)
#' analyzeData(img, imageFeatParam("intensity"), polygons = polys)
#' analyzeData(polys, imageFeatParam("morphology"))
#' @seealso [image_feat_param], [calculateImageFeatures()]
#' @md
NULL

#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "giottoLargeImage", param = "intensityImageFeatParam"),
    function(x, param, polygons, verbose = NULL, ...) {
        polygons <- .image_feat_polygons(polygons)
        x <- .image_feat_channels(x, param$channels)
        ov <- calculateOverlap(polygons, x, name_overlap = ".image_feat",
            fun = param$fun, progress = isTRUE(verbose), verbose = FALSE)
        dt <- ov@overlaps$intensity[[".image_feat"]][]
        ids <- polygons[]$poly_ID
        m <- as.matrix(dt[, -1L])
        m <- m[match(ids, dt$poly_ID), , drop = FALSE]
        rownames(m) <- ids
        m[is.nan(m)] <- NA_real_
        n_na <- sum(!stats::complete.cases(m))
        if (n_na > 0L) {
            warning(sprintf(paste(
                "[calculateImageFeatures] %d of %d polygons have no image",
                "pixels (outside the image); their intensities are NA."),
                n_na, length(ids)), call. = FALSE)
        }
        .image_feat_check_contract(m, ids, recipe = c(
            .image_feat_recipe(param, x), list(fun = param$fun)))
    }
)

# analyzeData(<polygons>, morphologyImageFeatParam) ####
#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "giottoPolygon", param = "morphologyImageFeatParam"),
    function(x, param, ...) {
        analyzeData(x[], param, ...)
    }
)

#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "SpatVector", param = "morphologyImageFeatParam"),
    function(x, param, ...) {
        checkmate::assert_true(terra::is.polygons(x))
        if (!nzchar(terra::crs(x))) terra::crs(x) <- "local" # planar units
        area <- terra::expanse(x, transform = FALSE)
        perim <- terra::perim(x)
        elong <- vapply(seq_len(nrow(x)), function(i) {
            # vertices once each (a ring repeats its first at the end)
            xy <- unique(terra::geom(x[i])[, c("x", "y"), drop = FALSE])
            if (nrow(xy) < 3L) return(NA_real_)
            ev <- eigen(stats::cov(xy), symmetric = TRUE,
                only.values = TRUE)$values
            sqrt(max(ev[1L], 0) / max(ev[2L], 1e-12))
        }, numeric(1L))
        m <- cbind(area = area, perimeter = perim,
            circularity = 4 * pi * area / pmax(perim, 1e-12)^2,
            elongation = elong)
        ids <- x$poly_ID %null% as.character(seq_len(nrow(x)))
        rownames(m) <- ids
        .image_feat_check_contract(m, ids, recipe = list(
            method = "morphology", param = .image_feat_param_list(param)))
    }
)

# analyzeData(<image>, tileImageFeatParam) ####
# Dispatches on the VIRTUAL tile class: tiles and masks come from
# GiottoClass::imageTilePlan() and tilework; each engine only embeds them
# (.image_feat_embed()).
#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "giottoLargeImage", param = "tileImageFeatParam"),
    function(x, param, polygons, verbose = NULL, ...) {
        polygons <- .image_feat_polygons(polygons)
        ids <- polygons[]$poly_ID
        plan <- imageTilePlan(x, polygons = polygons, tile_um = param$tile_um,
            channels = param$channels, rgb = is.null(param$channels))
        vmsg(.v = verbose, sprintf(paste(
            "[calculateImageFeatures] %d polygons, tiles of %d px",
            "(%.3g per px)"), length(ids), plan$tile_px, plan$um_per_px))
        embed <- .image_feat_embedder(param)
        m <- NULL
        imageTileApply(plan, batch_size = param$batch_size,
            block = param$block_px, FUN = function(k, tiles, masks) {
                f <- embed(tiles, masks, plan$um_per_px, polygons[][k])
                if (is.null(m)) {
                    m <<- matrix(NA_real_, length(ids), ncol(f),
                        dimnames = list(ids, colnames(f) %null%
                            paste0("f", seq_len(ncol(f)))))
                }
                m[k, ] <<- f
                invisible()
            })
        .image_feat_check_contract(m, ids, recipe = c(
            .image_feat_recipe(param, x),
            list(tile_um = param$tile_um, tile_px = plan$tile_px)))
    }
)

# analyzeData(<giotto>, imageFeatParam) ####
# Dispatches on the VIRTUAL class, so it serves every method: reads the
# polygons and the image with accessors and calls the plain-data method.
#' @rdname image_feat_methods
#' @param spat_unit spatial unit whose polygons are featurised
#' @param image_name name of the image (not needed for morphology)
setMethod("analyzeData",
    signature(x = "giotto", param = "imageFeatParam"),
    function(x, param, spat_unit = NULL, image_name = NULL, verbose = NULL,
        ...) {
        spat_unit <- set_default_spat_unit(gobject = x, spat_unit = spat_unit)
        polys <- getPolygonInfo(x, name = spat_unit,
            return_giottoPolygon = TRUE, verbose = FALSE)
        if (methods::is(param, "morphologyImageFeatParam")) {
            return(analyzeData(polys, param, verbose = verbose, ...))
        }
        if (is.null(image_name)) {
            stop("[calculateImageFeatures] method '",
                .image_feat_method(param), "' needs an image_name.",
                call. = FALSE)
        }
        img <- getGiottoImage(x, name = image_name)
        res <- analyzeData(img, param, polygons = polys, verbose = verbose,
            ...)
        attr(res, "recipe")$image <- image_name
        res
    }
)


# engines ####

# A function(tiles, masks, um_per_px, polys) -> polygons x features matrix.
.image_feat_embedder <- function(param) {
    if (methods::is(param, "customTileImageFeatParam")) return(param$fun)
    if (methods::is(param, "uni2TileImageFeatParam")) {
        return(.image_feat_embedder_uni2(param))
    }
    stop("[calculateImageFeatures] no engine for ", class(param)[[1L]],
        call. = FALSE)
}

# UNI2-h through reticulate. The model is loaded once, on the first batch.
.image_feat_embedder_uni2 <- function(param) {
    mod <- NULL
    function(tiles, masks, um_per_px, polys) {
        if (dim(tiles)[4L] != 3L) {
            stop("[calculateImageFeatures] uni2 needs 3 (RGB) channels.",
                call. = FALSE)
        }
        if (is.null(mod)) {
            set_giotto_python_path(param$python_env)
            package_check(c("torch", "timm", "PIL"),
                repository = c("pip:torch", "pip:timm", "pip:Pillow"))
            mod <<- reticulate::import_from_path("image_features_uni2",
                path = system.file("python", package = "Giotto"))
            mod$load()
        }
        if (!is.integer(tiles)) {
            tiles <- round(tiles)
            storage.mode(tiles) <- "integer"
        }
        out <- mod$embed(
            reticulate::r_to_py(tiles)$astype("uint8"),
            reticulate::r_to_py(masks)
        )
        matrix(as.numeric(out), nrow = dim(tiles)[1L])
    }
}


# helpers ####

.image_feat_polygons <- function(polygons) {
    if (inherits(polygons, "SpatVector")) {
        polygons <- createGiottoPolygon(polygons, verbose = FALSE)
    }
    if (!inherits(polygons, "giottoPolygon")) {
        stop("[calculateImageFeatures] `polygons` must be a giottoPolygon ",
            "or a polygon SpatVector.", call. = FALSE)
    }
    polygons
}

# Keep only `channels` (names or indices) of the image's raster; the other
# slots (extent, affine) stay valid and nothing is resampled. Layers without
# unique names get channel_<i>.
.image_feat_channels <- function(img, channels = NULL) {
    r <- img[]
    nms <- names(r)
    if (is.null(nms) || anyDuplicated(nms) || !all(nzchar(nms))) {
        nms <- sprintf("channel_%d", seq_len(terra::nlyr(r)))
        names(r) <- nms
    }
    if (!is.null(channels)) {
        idx <- if (is.numeric(channels)) as.integer(channels) else
            match(channels, nms)
        bad <- is.na(idx) | idx < 1L | idx > length(nms)
        if (any(bad)) {
            stop("[calculateImageFeatures] channels not in the image: ",
                toString(channels[bad]), ". It has: ", toString(nms),
                call. = FALSE)
        }
        r <- r[[idx]]
    }
    img@raster_object <- r
    img
}

# the param's settings for the recipe; functions (a custom model) are left
# out, since a stored closure would carry its whole environment
.image_feat_param_list <- function(param) {
    p <- methods::slot(param, "param")
    p[!vapply(p, is.function, logical(1L))]
}

.image_feat_recipe <- function(param, img) {
    rec <- list(method = .image_feat_method(param),
        param = .image_feat_param_list(param),
        image_class = class(img)[[1L]], channels = names(img[]),
        um_per_px = pixelSize(img))
    if (inherits(img, "giottoAffineImage")) rec$affine <- img@affine$affine
    rec
}

# The contract every plain-data method returns: a numeric polygons x
# features matrix, rows named by polygon ID in order, unique feature names.
.image_feat_check_contract <- function(m, ids, recipe = NULL) {
    if (!is.matrix(m) || !is.numeric(m) || nrow(m) != length(ids) ||
            !identical(rownames(m), as.character(ids)) ||
            is.null(colnames(m)) || anyDuplicated(colnames(m))) {
        stop("[calculateImageFeatures] a method must return a numeric ",
            "polygons x features matrix with polygon IDs as row names and ",
            "unique feature names.", call. = FALSE)
    }
    attr(m, "recipe") <- recipe
    m
}
