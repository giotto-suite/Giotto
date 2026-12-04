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
#
# Tile models are engines in the same way: each is an analyzeData() method on
# plain data, the batch of tiles (an array), for its own param class:
#
#   analyzeData(<array>, <timmTileImageFeatParam>, masks, ...)   any timm model
#   analyzeData(<array>, <customTileImageFeatParam>, masks, ...) an R function
#
# uni2TileImageFeatParam is a timm preset. Another package adds a model by
# defining a class that contains tileImageFeatParam and one such method.

#' @title Image feature params
#' @name image_feat_param
#' @description
#' Parameter objects for per-polygon image features through [analyzeData()].
#' Use them through [calculateImageFeatures()] and its specific wrappers
#' ([calculateImageIntensity()], [calculateMorphology()],
#' [calculateImageEmbedding()]), or pass one to [analyzeData()] with a
#' `giotto` object, or with an image and polygons directly.
#' @param method character. `"intensity"`, `"morphology"`, `"uni2"`,
#'   `"timm"` or `"custom"`.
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
#' tile models: a square tile centred on each polygon, with the polygon's
#' mask, goes through a model. Shared parameters:
#' \describe{
#'   \item{`tile_um`}{side of the tile, in the polygons' units (default
#'     112).}
#'   \item{`channels`}{image layers; `NULL` (default) = the image as RGB (a
#'     single channel is repeated, only the first three of more are used).}
#'   \item{`batch_size`}{tiles per call of the model (default 64).}
#'   \item{`block_px`}{tiles are cut from windows of about this many image
#'     pixels square, read once each (default 2048).}
#'   \item{`name`}{short name of the model, used for the default feature
#'     type `"image_<name>"`.}
#'   \item{`h5_file`}{any tile engine: write the embeddings to this HDF5
#'     file (dataset `"embedding"`, float32, polygons x features, plus
#'     `"cell_ids"`) as they are computed, instead of returning them in
#'     memory. The result is an HDF5-backed `DelayedMatrix`: the
#'     expression of a million cells by 1536 features never enters R's
#'     memory and is read in blocks by `runPCA()` and other functions.
#'     Needs the HDF5Array package.}
#'   \item{`overwrite`}{replace an existing `h5_file` (default `FALSE`:
#'     an existing file is an error).}
#' }
#' Engines:
#' \describe{
#'   \item{`"timm"` (`timmTileImageFeatParam`)}{any model the Python package
#'     `timm` can build: Hugging Face hub models such as
#'     `"hf-hub:MahmoodLab/UNI2-h"`, `"hf-hub:bioptimus/H-optimus-0"`,
#'     `"hf-hub:paige-ai/Virchow2"` or `"hf-hub:owkin/phikon-v2"`, and timm's
#'     own architectures. `model` (required): the timm model name.
#'     `model_args`: named list passed to `timm.create_model()` (some hub
#'     models need extra arguments, see their model cards). `pooling`:
#'     `"mask"` (default: output tokens or feature-map cells averaged over
#'     the polygon's mask, weighted by its area in each patch), `"model"`
#'     (the model's own pooled embedding, e.g. its class token) or `"mean"`
#'     (all tokens averaged). `input_px`, `mean`, `std`: input size and
#'     normalisation; `NULL` (default) uses the model's pretrained
#'     configuration. The model runs in a worker R session
#'     ([GiottoUtils::py_run()]) whose Python environment (`torch`, `timm`,
#'     `pillow`) is built on first use; `python_env` (or option
#'     `giotto.py_python = list(timm = "/path/to/python")`) uses an own
#'     Python with those packages instead. `device` (`NULL`: CUDA, then MPS,
#'     then CPU) and `threads` (torch CPU threads; `NULL`, the default, lets
#'     torch choose). Gated hub models need a Hugging Face token with
#'     access. `revision`: pin a hub model to a commit, branch or tag.
#'     `checkpoint`: path to a local weights file (`.safetensors`, `.pth`,
#'     `.bin`; a state dict) loaded into the architecture instead of the
#'     pretrained weights, e.g. a fine-tuned model; `checkpoint_strict`
#'     (default `TRUE`) requires its keys to match the model. The weights
#'     used are recorded in the recipe and the object history: the hub
#'     commit, the checkpoint's sha256 and the number of parameters.
#'     Please cite the model you use.}
#'   \item{`"uni2"` (`uni2TileImageFeatParam`)}{UNI2-h (Chen et al. 2024), a
#'     preset of `"timm"` with the model's architecture arguments, 224 px
#'     input, ImageNet normalisation and mask pooling; the other `"timm"`
#'     parameters apply.}
#'   \item{`"custom"` (`customTileImageFeatParam`)}{`fun`: an R function
#'     `function(tiles, masks, um_per_px, polys)` returning a polygons x
#'     features matrix. `tiles` is an array polygons x pixels x pixels x
#'     channels (RGB 0-255, white outside the image, for `channels = NULL`),
#'     `masks` a logical array polygons x pixels x pixels, `polys` the
#'     batch's polygons (`SpatVector`).}
#' }
#' A new engine is a class that contains `tileImageFeatParam` with an
#' [analyzeData()] method for `x = "array"` (see [image_feat_methods]).
#' @references
#' Chen RJ, Ding T, Lu MY, et al. Towards a general-purpose foundation model
#' for computational pathology. Nature Medicine 30, 850-862 (2024).
#' \doi{10.1038/s41591-024-02857-3}
#' @returns an `imageFeatParam`-inheriting object
#' @examples
#' p <- imageFeatParam("intensity", channels = c("DAPI", "CD3"))
#' p$channels
#' imageFeatParam("uni2", tile_um = 56)
#' imageFeatParam("timm", model = "hf-hub:bioptimus/H-optimus-0",
#'     model_args = list(init_values = 1e-5, dynamic_img_size = FALSE))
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
#' @exportClass timmTileImageFeatParam
setClass("timmTileImageFeatParam", contains = "tileImageFeatParam")

#' @rdname image_feat_param
#' @exportClass uni2TileImageFeatParam
setClass("uni2TileImageFeatParam", contains = "timmTileImageFeatParam")

#' @rdname image_feat_param
#' @exportClass customTileImageFeatParam
setClass("customTileImageFeatParam", contains = "tileImageFeatParam")

# param factory ####
#' @rdname image_feat_param
#' @export
imageFeatParam <- function(method = c("intensity", "morphology", "uni2",
        "timm", "custom"), ...) {
    method <- match.arg(tolower(method), c("intensity", "morphology", "uni2",
        "timm", "custom"))
    switch(method,
        "intensity" = .image_feat_param_intensity(...),
        "morphology" = .image_feat_param_morphology(...),
        "uni2" = .image_feat_param_uni2(...),
        "timm" = .image_feat_param_timm(...),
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

# defaults of the tile settings, shared by the tile params and
# exportImageTiles(): 112 um tiles (UNI2-h's training field of view at
# 0.5 um/px), model batches of 64 tiles, windows of 2048 px
.image_tile_defaults <- list(tile_um = 112, batch_size = 64L,
    block_px = 2048L)

# shared tile settings
.image_feat_param_tile <- function(p) {
    d <- .image_tile_defaults
    p$tile_um <- as.numeric(p$tile_um %null% d$tile_um)
    p$batch_size <- as.integer(p$batch_size %null% d$batch_size)
    p$block_px <- as.integer(p$block_px %null% d$block_px)
    checkmate::assert_number(p$tile_um, lower = 0)
    checkmate::assert_int(p$batch_size, lower = 1L)
    checkmate::assert_int(p$block_px, lower = 1L)
    if (!is.null(p$h5_file)) {
        checkmate::assert_string(p$h5_file, pattern = "\\.(h5|hdf5)$")
        checkmate::assert_directory_exists(dirname(p$h5_file))
        p$h5_file <- normalizePath(p$h5_file, mustWork = FALSE)
    }
    p$overwrite <- isTRUE(p$overwrite)
    if (!is.null(p$name)) {
        checkmate::assert_string(p$name, pattern = "^[A-Za-z0-9_.-]+$")
    }
    .image_feat_assert_channels(p$channels)
    p
}

# any timm model; `class` lets presets reuse the checks
.image_feat_param_timm <- function(..., .class = "timmTileImageFeatParam") {
    p <- new(.class, param = list(...))
    checkmate::assert_string(p$model, min.chars = 1L)
    p$model_args <- p$model_args %null% list()
    checkmate::assert_list(p$model_args, names = "unique")
    p$pooling <- match.arg(p$pooling %null% "mask", c("mask", "model",
        "mean"))
    checkmate::assert_int(p$input_px, lower = 1L, null.ok = TRUE)
    checkmate::assert_numeric(p$mean, len = 3L, null.ok = TRUE)
    checkmate::assert_numeric(p$std, len = 3L, lower = 0, null.ok = TRUE)
    checkmate::assert_int(p$threads, lower = 1L, null.ok = TRUE)
    if (!is.null(p$threads)) p$threads <- as.integer(p$threads)
    checkmate::assert_string(p$device, null.ok = TRUE)
    checkmate::assert_string(p$revision, min.chars = 1L, null.ok = TRUE)
    if (!is.null(p$checkpoint)) {
        checkmate::assert_file_exists(p$checkpoint)
        p$checkpoint <- normalizePath(p$checkpoint)
    }
    p$checkpoint_strict <- p$checkpoint_strict %null% TRUE
    checkmate::assert_flag(p$checkpoint_strict)
    p$name <- p$name %null% .image_feat_model_name(p$model)
    .image_feat_param_tile(p)
}

# UNI2-h as a timm preset (architecture from the model card)
.image_feat_param_uni2 <- function(...) {
    a <- list(...)
    preset <- list(
        model = "hf-hub:MahmoodLab/UNI2-h",
        model_args = list(img_size = 224L, patch_size = 14L, depth = 24L,
            num_heads = 24L, init_values = 1e-5, embed_dim = 1536L,
            mlp_ratio = 2.66667 * 2, num_classes = 0L,
            no_embed_class = TRUE, mlp_layer = "timm.layers.SwiGLUPacked",
            act_layer = "torch.nn.SiLU", reg_tokens = 8L,
            dynamic_img_size = TRUE),
        input_px = 224L, mean = c(0.485, 0.456, 0.406),
        std = c(0.229, 0.224, 0.225), pooling = "mask", name = "uni2")
    for (nm in setdiff(names(preset), names(a))) a[[nm]] <- preset[[nm]]
    do.call(.image_feat_param_timm, c(a, list(.class =
        "uni2TileImageFeatParam")))
}

.image_feat_param_custom <- function(...) {
    p <- new("customTileImageFeatParam", param = list(...))
    if (!is.function(p$fun)) {
        stop("[imageFeatParam] method 'custom' needs `fun`, a function of ",
            "(tiles, masks, um_per_px, polys).", call. = FALSE)
    }
    p$name <- p$name %null% "custom"
    .image_feat_param_tile(p)
}

# "hf-hub:bioptimus/H-optimus-0" -> "h_optimus_0"
.image_feat_model_name <- function(model) {
    nm <- tolower(basename(sub("^[a-z-]+:", "", model)))
    nm <- gsub("[^a-z0-9]+", "_", nm)
    gsub("^_+|_+$", "", nm)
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

# the method's name, used for feature types and recipes; a tile model's is
# its `name`
.image_feat_method <- function(param) {
    if (methods::is(param, "intensityImageFeatParam")) return("intensity")
    if (methods::is(param, "morphologyImageFeatParam")) return("morphology")
    if (methods::is(param, "tileImageFeatParam") && !is.null(param$name)) {
        return(param$name)
    }
    class(param)[[1L]]
}

# timm models: the library that provides them (a model's own paper is
# named by its hub card)
setMethod("methodCitation", "timmTileImageFeatParam", function(x, ...) {
    utils::bibentry(
        bibtype = "Misc",
        author = "Ross Wightman",
        title = "PyTorch Image Models",
        year = 2019,
        publisher = "GitHub",
        doi = "10.5281/zenodo.4414861",
        url = "https://github.com/huggingface/pytorch-image-models"
    )
})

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
#' read the polygons of `spat_unit` and the image `image_name` first. Tile
#' models are engines with a method on one batch of tiles (`x` an array),
#' returning a tiles x features matrix; a new model is a param class
#' containing `tileImageFeatParam` with such a method.
#' @param x a `giottoLargeImage` (incl. `giottoAffineImage`), a
#'   `giottoPolygon` or `SpatVector` (morphology), a `giotto` object, or for
#'   a tile model engine an array of tiles (tiles x pixels x pixels x
#'   channels; see [image_feat_param])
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
        if (!is.null(param$channels)) {
            x <- x[[imageLayerIndex(x, param$channels)]]
        }
        ov <- calculateOverlap(polygons, x, name_overlap = ".image_feat",
            fun = param$fun, progress = isTRUE(verbose), verbose = FALSE)
        dt <- overlaps(ov, ".image_feat")[]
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
        elong <- .polygon_elongation(x)
        m <- cbind(area = area, perimeter = perim,
            circularity = 4 * pi * area / pmax(perim, 1e-12)^2,
            elongation = elong)
        ids <- x$poly_ID %null% as.character(seq_len(nrow(x)))
        rownames(m) <- ids
        .image_feat_check_contract(m, ids, recipe = list(
            method = "morphology", param = .image_feat_param_list(param)))
    }
)

# Elongation of each polygon: sqrt of the ratio of the eigenvalues of the
# covariance of its vertices (each once; a ring repeats its first), from
# one geometry table, NA below 3 vertices.
.polygon_elongation <- function(x) {
    g <- data.table::as.data.table(terra::geom(x)[, c("geom", "x", "y")])
    g <- unique(g)
    st <- g[, list(n = .N, sxx = stats::var(x), syy = stats::var(y),
        sxy = stats::cov(x, y)), by = "geom"]
    half_tr <- (st$sxx + st$syy) / 2
    disc <- sqrt(pmax(half_tr^2 - (st$sxx * st$syy - st$sxy^2), 0))
    e <- sqrt(pmax(half_tr + disc, 0) / pmax(half_tr - disc, 1e-12))
    e[st$n < 3L] <- NA_real_
    out <- rep(NA_real_, nrow(x))
    out[st$geom] <- e
    out
}

# analyzeData(<image>, tileImageFeatParam) ####
# Dispatches on the VIRTUAL tile class: tiles and masks come from
# GiottoClass::imageTilePlan() and tilework; each engine only embeds them,
# through its own analyzeData(<array>, <engine param>) method.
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
        .image_feat_h5_check(param)
        sink <- .image_feat_sink(ids, param$h5_file)
        imageTileApply(plan, batch_size = param$batch_size,
            block = param$block_px, FUN = function(k, tiles, masks) {
                f <- analyzeData(tiles, param, masks = masks,
                    um_per_px = plan$um_per_px, polys = polygons[][k])
                if (!is.matrix(f) || nrow(f) != length(k)) {
                    stop("[calculateImageFeatures] a tile model must ",
                        "return a polygons x features matrix with one row ",
                        "per tile.", call. = FALSE)
                }
                sink$put(k, f)
                invisible()
            })
        m <- sink$result()
        rownames(m) <- ids
        .image_feat_check_contract(m, ids, recipe = c(
            .image_feat_recipe(param, x),
            list(tile_um = param$tile_um, tile_px = plan$tile_px)))
    }
)

# timm engines: one Python worker cuts and embeds every tile (the model
# loads once); see .image_feat_timm_worker()
#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "giottoLargeImage", param = "timmTileImageFeatParam"),
    function(x, param, polygons, verbose = NULL, ...) {
        polygons <- .image_feat_polygons(polygons)
        ids <- polygons[]$poly_ID
        plan <- imageTilePlan(x, polygons = polygons, tile_um = param$tile_um,
            channels = param$channels, rgb = is.null(param$channels))
        vmsg(.v = verbose, sprintf(paste(
            "[calculateImageFeatures] %d polygons, tiles of %d px",
            "(%.3g per px)"), length(ids), plan$tile_px, plan$um_per_px))
        .image_feat_h5_check(param)
        m <- .image_feat_timm_image(plan, param, ids = ids,
            verbose = verbose)
        # read before renaming: dimnames<- on an HDF5-backed
        # DelayedMatrix returns a new object without them
        weights <- attr(m, "weights")
        py_versions <- attr(m, "py_versions")
        rownames(m) <- ids
        .image_feat_check_contract(m, ids, recipe = c(
            .image_feat_recipe(param, x),
            list(tile_um = param$tile_um, tile_px = plan$tile_px,
                weights = weights, py_versions = py_versions)))
    }
)

# An existing h5_file is replaced only with overwrite = TRUE
.image_feat_h5_check <- function(param) {
    if (!is.null(param$h5_file) && file.exists(param$h5_file)) {
        if (!isTRUE(param$overwrite)) {
            stop("[calculateImageFeatures] ", param$h5_file, " exists; use ",
                "overwrite = TRUE", call. = FALSE)
        }
        unlink(param$h5_file)
    }
}

# Where batches of features go: an in-memory matrix, or (h5_file) the same
# HDF5 layout as the timm worker writes: dataset "embedding" (polygons x
# features for row-major readers, float32) and "cell_ids". `put(k, f)` writes
# rows `k`; `result()` gives polygons x features (HDF5-backed for a file).
.image_feat_sink <- function(ids, h5_file = NULL) {
    m <- NULL
    n <- length(ids)
    if (is.null(h5_file)) {
        return(list(
            put = function(k, f) {
                if (is.null(m)) {
                    m <<- matrix(NA_real_, n, ncol(f), dimnames = list(NULL,
                        colnames(f) %null% paste0("f", seq_len(ncol(f)))))
                }
                m[k, ] <<- f
            },
            result = function() m
        ))
    }
    package_check(c("rhdf5", "HDF5Array"), repository = c("Bioc", "Bioc"))
    nm <- NULL
    list(
        put = function(k, f) {
            if (is.null(nm)) {
                nm <<- colnames(f) %null% paste0("f", seq_len(ncol(f)))
                rhdf5::h5createFile(h5_file)
                rhdf5::h5createDataset(h5_file, "embedding",
                    dims = c(ncol(f), n), H5type = "H5T_IEEE_F32LE",
                    chunk = c(ncol(f), min(n, 1024L)))
                rhdf5::h5write(as.character(ids), h5_file, "cell_ids")
            }
            rhdf5::h5write(t(f), h5_file, "embedding",
                index = list(NULL, as.integer(k)))
        },
        result = function() {
            out <- t(HDF5Array::HDF5Array(h5_file, "embedding"))
            colnames(out) <- nm
            out
        }
    )
}

# analyzeData(<giotto>, morphologyImageFeatParam): no image ####
#' @rdname image_feat_methods
setMethod("analyzeData",
    signature(x = "giotto", param = "morphologyImageFeatParam"),
    function(x, param, spat_unit = NULL, verbose = NULL, ...) {
        spat_unit <- set_default_spat_unit(gobject = x, spat_unit = spat_unit)
        polys <- getPolygonInfo(x, name = spat_unit,
            return_giottoPolygon = TRUE, verbose = FALSE)
        analyzeData(polys, param, verbose = verbose, ...)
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
# analyzeData(<array>, <tile model param>): one batch of tiles in, a tiles x
# features matrix out. Tiles and masks are as described in ?image_feat_param.

#' @rdname image_feat_methods
#' @param masks logical array tiles x pixels x pixels: each tile's own
#'   polygon (tile model engines)
#' @param um_per_px numeric. the tiles' pixel size, in the polygons' units
#' @param polys `SpatVector` of the batch's polygons, in the object's frame
#' @md
#' @export
setMethod("analyzeData",
    signature(x = "array", param = "customTileImageFeatParam"),
    function(x, param, masks = NULL, um_per_px = NULL, polys = NULL, ...) {
        as.matrix(param$fun(x, masks, um_per_px, polys))
    }
)

#' @rdname image_feat_methods
#' @export
setMethod("analyzeData",
    signature(x = "array", param = "timmTileImageFeatParam"),
    function(x, param, masks = NULL, verbose = NULL, ...) {
        if (length(dim(x)) != 4L || dim(x)[[4L]] != 3L) {
            stop("[calculateImageFeatures] '", .image_feat_method(param),
                "' needs RGB tiles (3 channels).", call. = FALSE)
        }
        .image_feat_timm_py(param, list(tiles = x, masks = masks,
            batch_size = param$batch_size), verbose = verbose)
    }
)

# timm in Python ####
# timm models run in a worker R session through GiottoUtils::py_run(), with
# an environment holding torch, timm and Pillow (built by uv on first use,
# or the user's own Python: param `python_env` or option
# giotto.py_python = list(timm = )). Each call starts one worker, so a whole
# image is embedded in one call: the worker reopens the image and cuts the
# tiles itself with tilework, block by block, and loads the model once.

# torch 2.15's MPS backend calls an API macOS 14 (Darwin 23) lacks and
# aborts the process there; earlier versions work
.image_feat_timm_requirements <- c("torch",
    "torch<2.15; sys_platform == 'darwin' and platform_release < '24'",
    "timm", "pillow")

# embed every tile of an imageTilePlan in one worker
.image_feat_timm_image <- function(plan, param, ids = NULL,
    verbose = NULL) {
    data <- list(
        h5_file = param$h5_file, ids = if (!is.null(param$h5_file)) ids,
        raster = tilework::rasterSpec(plan$raster),
        plan = plan$plan,
        polygons = if (!is.null(plan$polygons)) terra::wrap(plan$polygons),
        lyr = plan$lyr, fill = plan$fill,
        value_range = plan$value_range %null% imageValueRange(plan$raster),
        batch_size = param$batch_size, block = param$block_px)
    .image_feat_timm_py(param, data, verbose = verbose)
}

.image_feat_timm_py <- function(param, data, verbose = NULL) {
    args <- c(data, list(
        module_dir = system.file("python", package = "Giotto"),
        model = param$model, model_args = param$model_args,
        device = param$device, threads = param$threads,
        checkpoint = param$checkpoint, strict = param$checkpoint_strict,
        revision = param$revision,
        input_px = param$input_px, mean = param$mean, std = param$std,
        pooling = param$pooling))
    h5 <- !is.null(data$h5_file)
    if (h5) package_check("HDF5Array", repository = "Bioc")
    out <- GiottoUtils::py_run(.image_feat_timm_worker, args = args,
        requirements = c(.image_feat_timm_requirements, if (h5) "h5py"),
        python_version = ">=3.10,<3.14", name = "timm",
        python = param$python_env, verbose = isTRUE(verbose))
    keep <- attributes(out)[c("weights", "py_versions")]
    if (h5) {
        # h5py writes (polygons, features) row-major, which R reads as
        # features x polygons: transposing is a delayed op, no copy
        out <- t(HDF5Array::HDF5Array(out$h5_file, "embedding"))
    }
    colnames(out) <- paste0("f", seq_len(ncol(out)))
    for (a in names(keep)) attr(out, a) <- keep[[a]]
    out
}

# Runs in the worker. Self-contained (py_run(package = FALSE)): it uses only
# terra, tilework and reticulate. Loading Giotto would load data.table,
# whose OpenMP runtime crashes PyTorch. Two modes: `tiles` (+ `masks`) given,
# or an image (`raster`, a tilework::rasterSpec(), and its pointTilePlan
# `plan`) whose tiles are cut here with tilework::pointTileApply(), the
# same function GiottoClass::imageTileApply() runs on.
.image_feat_timm_worker <- function(module_dir, model, model_args, device,
        threads, input_px, mean, std, pooling, tiles = NULL, masks = NULL,
        raster = NULL, plan = NULL, polygons = NULL,
        lyr = NULL, fill = 255L, value_range = NULL, batch_size = 64L,
        block = 2048L,
        checkpoint = NULL, strict = TRUE, revision = NULL, h5_file = NULL,
        ids = NULL) {
    # model_args naming a Python object ("timm.layers.SwiGLUPacked",
    # "torch.nn.SiLU") become that object
    py_obj <- "^(timm|torch)(\\.[A-Za-z_][A-Za-z0-9_]*)+$"
    model_args <- lapply(model_args, function(v) {
        if (!(is.character(v) && length(v) == 1L && grepl(py_obj, v))) {
            return(v)
        }
        parts <- strsplit(v, ".", fixed = TRUE)[[1L]]
        mod <- reticulate::import(paste(utils::head(parts, -1L),
            collapse = "."))
        mod[[utils::tail(parts, 1L)]]
    })
    # torch's own OpenMP threads crash next to data.table's (only loaded
    # when the tool runs in the calling session, giotto.py_isolate = FALSE)
    if (is.null(threads) && "data.table" %in% loadedNamespaces()) {
        threads <- 1L
    }
    py <- reticulate::import_from_path("image_features_timm",
        path = module_dir)
    key <- py$load(model, model_args, device = device,
        threads = if (is.null(threads)) NULL else as.integer(threads),
        checkpoint = checkpoint, strict = strict, revision = revision)
    weights <- reticulate::py_to_r(py$weights_info(key))
    # tiles as the model's uint8 input: tiles cut here are rescaled from the
    # image's value range (as GiottoClass:::.tile_rgb() does; this worker
    # must not load GiottoClass), given tiles are already 0-255. Values
    # outside 0-255 are clipped, never wrapped.
    if (is.null(fill) || is.na(fill)) fill <- 255L
    if (is.null(value_range)) value_range <- c(0, 255)
    as_input <- function(t, rescale = FALSE) {
        if (rescale && !identical(as.numeric(value_range), c(0, 255))) {
            t <- (t - value_range[[1L]]) *
                (255 / (value_range[[2L]] - value_range[[1L]]))
        }
        # NA pixels (outside the image, or missing inside) get the fill
        if (anyNA(t)) t[is.na(t)] <- fill
        t[] <- pmin(pmax(round(t), 0L), 255L)
        storage.mode(t) <- "integer"
        reticulate::r_to_py(t)$astype("uint8")
    }
    kw <- list(input_px = input_px,
        mean = if (is.null(mean)) NULL else as.list(mean),
        std = if (is.null(std)) NULL else as.list(std),
        pooling = pooling, batch_size = as.integer(batch_size))
    embed <- function(t, m, rescale = FALSE) {
        out <- do.call(py$embed, c(list(key, as_input(t, rescale),
            if (is.null(m)) NULL else reticulate::r_to_py(m)), kw))
        matrix(as.numeric(out), nrow = dim(t)[1L])
    }
    if (!is.null(tiles)) {
        out <- embed(tiles, masks)
        attr(out, "weights") <- weights
        return(out)
    }

    r <- tilework::rasterFromSpec(raster)
    n <- length(plan)
    out <- NULL
    if (is.null(h5_file)) {
        keep <- function(f, k) {
            if (is.null(out)) out <<- matrix(NA_real_, n, ncol(f))
            out[k, ] <<- f
            NULL
        }
    } else {
        # embeddings go from Python straight to the file, never through R
        py$h5_open(h5_file, n, ids = ids)
        on.exit(py$h5_close(h5_file), add = TRUE)
        embed <- function(t, m, rescale) list(t = t, m = m)
        keep <- function(f, k) {
            do.call(py$embed_to_h5, c(list(key, h5_file,
                as.integer(k - 1L), as_input(f$t, rescale = TRUE),
                if (is.null(f$m)) NULL else reticulate::r_to_py(f$m)), kw))
            NULL
        }
    }
    # outside pixels read as NA and get the fill after rescaling
    tilework::pointTileApply(r, plan,
        FUN = function(tiles, masks, i) keep(embed(tiles, masks, TRUE), i),
        y = if (is.null(polygons)) NULL else terra::unwrap(polygons),
        field = ".idx", lyr = lyr, fill = NA, batch_size = batch_size,
        block = block)
    if (!is.null(h5_file)) {
        py$h5_close(h5_file)
        out <- list(h5_file = h5_file)
    }
    attr(out, "weights") <- weights
    out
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
    if (inherits(img, "giottoAffineImage")) rec$affine <- affine(img)[]
    rec
}

# The contract every plain-data method returns: a numeric polygons x
# features matrix, rows named by polygon ID in order, unique feature names.
.image_feat_check_contract <- function(m, ids, recipe = NULL) {
    # in memory, or on disk (an HDF5-backed DelayedMatrix, h5_file)
    on_disk <- inherits(m, "DelayedMatrix") && DelayedArray::type(m) %in%
        c("double", "integer")
    if (!(on_disk || (is.matrix(m) && is.numeric(m))) ||
            nrow(m) != length(ids) ||
            !identical(rownames(m), as.character(ids)) ||
            is.null(colnames(m)) || anyDuplicated(colnames(m))) {
        stop("[calculateImageFeatures] a method must return a numeric ",
            "polygons x features matrix with polygon IDs as row names and ",
            "unique feature names.", call. = FALSE)
    }
    attr(m, "recipe") <- recipe
    m
}
