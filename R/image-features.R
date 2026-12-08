# image embeddings: the wrapper ####
#
# calculateImageEmbedding() only builds an imageFeatParam, calls
# analyzeData(<giotto>, param) (imagefeat-param.R) and writes the result as
# the expression of the spatial unit (.image_feat_run()). Per-cell channel
# intensities and polygon shape are not embeddings: they are
# aggregateFeatures(image_names =) and addStatistics(stats = "shape").


#' @title Image embeddings of polygons
#' @name calculateImageEmbedding
#' @description
#' Run a model on a square tile of a Giotto image centred on each polygon of
#' a spatial unit (cells, nuclei, or tiles from [tessellate()]), pool its
#' output over the polygon's mask, and store the result as the expression of
#' that spatial unit (features by polygons). Downstream it is used like any
#' other expression: [runPCA()], clustering, [runWNN()] together with RNA.
#'
#' The model is `"uni2"` (the UNI2-h pathology foundation model, Chen et al.
#' 2024), any other model the Python package `timm` can build (e.g.
#' `"hf-hub:bioptimus/H-optimus-0"`), your own R function of the tiles and
#' masks, or a tile model param from another package (see
#' [image_feat_param]).
#'
#' Works on `giottoLargeImage` and `giottoAffineImage`. An affine image is
#' read through its transform: the polygons are mapped into the image's own
#' pixel frame, so pixels are never resampled. The pixel size comes from the
#' image ([pixelSize()]).
#'
#' Mean channel intensities per cell are [aggregateFeatures()] with
#' `image_names =` and `fun = "mean"`; polygon shape is
#' [addStatistics()] with `stats = "shape"`.
#' @inheritParams data_access_params
#' @param spat_unit spatial unit whose polygons are embedded
#' @param image_name name of the image (`giottoLargeImage` or
#'   `giottoAffineImage`)
#' @param channels image layers (names or indices). `NULL` (default): the
#'   image as RGB.
#' @param feat_type feature type to store the features under. `NULL`
#'   (default) uses `"image_<name>"`: `"image_uni2"`, `"image_h_optimus_0"`
#'   for `"hf-hub:bioptimus/H-optimus-0"`, `"image_custom"` for a function.
#' @param name name of the expression values (default `"raw"`)
#' @param add_centroids logical. Add the polygons' centroids as spatial
#'   locations of `spat_unit` when it has none, so spatial functions can use
#'   the features right away.
#' @param return_gobject logical. Return the giotto object (default) or the
#'   polygons x features matrix.
#' @param verbose be verbose
#' @param ... further parameters of the tile model param (see
#'   [image_feat_param]), e.g. `model_args`, `pooling`, `overwrite`
#' @returns the giotto object with expression `name` of `spat_unit` and
#'   `feat_type`, or the polygons x features matrix with
#'   `return_gobject = FALSE`. The expression's `misc` slot holds how it was
#'   made (model, parameters, weights, image, channels, pixel size,
#'   transform), and the call and param are recorded in the object's
#'   parameters.
#' @details
#' Polygons outside the image get white tiles. Tiles need square pixels in
#' the object's frame: an affine with shear or unequal x and y scale (more
#' than 1%) is an error.
#' @references
#' Chen RJ, Ding T, Lu MY, et al. Towards a general-purpose foundation model
#' for computational pathology. Nat Med 30, 850-862 (2024).
#' \doi{10.1038/s41591-024-02857-3}. Please cite it when you use
#' `"uni2"`, and the paper of any other model you use.
#' @seealso [image_feat_param], [image_feat_methods], [imageTilePlan()],
#'   [aggregateFeatures()], [addStatistics()]
#' @examples
#' \dontrun{
#' g <- calculateImageEmbedding(g, spat_unit = "cell", image_name = "he")
#' g <- runPCA(g, spat_unit = "cell", feat_type = "image_uni2",
#'     expression_values = "raw", feats_to_use = NULL)
#' # any timm model
#' g <- calculateImageEmbedding(g, spat_unit = "cell", image_name = "he",
#'     model = "hf-hub:bioptimus/H-optimus-0",
#'     model_args = list(init_values = 1e-5, dynamic_img_size = FALSE))
#' }
#' @md
NULL

#' @rdname calculateImageEmbedding
#' @param model the tile model: `"uni2"`; any other character is a `timm`
#'   model name (e.g. `"hf-hub:bioptimus/H-optimus-0"`; pass `model_args`,
#'   `pooling` and the like through `...`); a function `function(tiles,
#'   masks, um_per_px, polys)` returning a polygons x features matrix; or a
#'   tile model param (`tileImageFeatParam`, e.g. from another package),
#'   used as is. See [image_feat_param].
#' @param tile_um numeric. side of the tile centred on each polygon, in the
#'   polygons' units (microns). `NULL`: 112.
#' @param batch_size integer. tiles per call of the model. `NULL`: 64.
#' @param h5_file character. Path of an HDF5 file
#'   (`.h5`) the embeddings are written to as they are computed (float32).
#'   The expression is then HDF5-backed instead of held in memory, for
#'   large numbers of cells. Needs the HDF5Array package. An existing file
#'   is an error unless `overwrite = TRUE` is given (in `...`).
#' @param python_env path of an own Python executable for `timm` models
#'   (incl. `"uni2"`) with `torch`, `timm` and `pillow`. `NULL` (default):
#'   option `giotto.py_python` (`list(timm = )`), else an environment built
#'   on first use ([GiottoUtils::py_run()]).
#' @export
calculateImageEmbedding <- function(gobject, spat_unit = NULL, image_name,
        model = "uni2", channels = NULL, tile_um = NULL, batch_size = NULL,
        python_env = NULL, feat_type = NULL, name = "raw",
        add_centroids = TRUE, return_gobject = TRUE, verbose = NULL,
        h5_file = NULL, ...) {
    tile <- list(channels = channels, tile_um = tile_um,
        batch_size = batch_size, h5_file = h5_file)
    param <- if (methods::is(model, "tileImageFeatParam")) {
        model
    } else if (is.function(model)) {
        do.call(imageFeatParam, c(list("custom", fun = model), tile,
            list(...)))
    } else if (identical(model, "uni2")) {
        do.call(imageFeatParam, c(list("uni2", python_env = python_env),
            tile, list(...)))
    } else {
        checkmate::assert_string(model, min.chars = 1L)
        do.call(imageFeatParam, c(list("timm", model = model,
            python_env = python_env), tile, list(...)))
    }
    res <- .image_feat_run(gobject, param, spat_unit = spat_unit,
        image_name = image_name, feat_type = feat_type, name = name,
        add_centroids = add_centroids, return_gobject = return_gobject,
        verbose = verbose)
    if (!return_gobject) return(res)
    update_giotto_params(res$gobject, description = "_image_embedding",
        attachments = .image_feat_attachments(param, res))
}


# internals ####

# Everything the wrappers share except the history entry, which each
# exported function records for its own call: run the verb on the giotto
# object and store the result as the expression of the spatial unit.
# Returns list(gobject, py_versions), or the matrix (return_gobject = FALSE).
.image_feat_run <- function(gobject, param, spat_unit = NULL,
        image_name = NULL, feat_type = NULL, name = "raw",
        add_centroids = TRUE, return_gobject = TRUE, verbose = NULL) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_character(name, len = 1L)
    checkmate::assert_flag(add_centroids)
    checkmate::assert_flag(return_gobject)
    if (!methods::is(param, "imageFeatParam")) {
        stop("[calculateImageEmbedding] `param` must be an imageFeatParam ",
            "(see ?imageFeatParam).", call. = FALSE)
    }
    spat_unit <- set_default_spat_unit(gobject = gobject,
        spat_unit = spat_unit)

    res <- analyzeData(gobject, param, spat_unit = spat_unit,
        image_name = image_name, verbose = verbose)
    if (!return_gobject) return(res)

    # image features are dense: a base matrix would be stored as a sparse
    # dgCMatrix (about 1.5x the memory, sparse code paths); a dense Matrix
    # or a disk-backed matrix is kept as it is
    fm <- t(res)
    if (is.matrix(fm)) fm <- Matrix::Matrix(fm, sparse = FALSE)
    ex <- createExprObj(fm,
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type %null% paste0("image_",
            .image_feat_method(param)),
        provenance = spat_unit,
        misc = attr(res, "recipe")
    )
    gobject <- setGiotto(gobject, ex, verbose = verbose)

    if (add_centroids && is.null(list_spatial_locations_names(gobject,
            spat_unit = spat_unit))) {
        gobject <- addSpatialCentroidLocations(gobject, poly_info = spat_unit,
            verbose = FALSE)
    }
    list(gobject = gobject, py_versions = attr(res, "recipe")$py_versions,
        weights = attr(res, "recipe")$weights)
}

# the history attachments: the param, and the Python versions a tool ran
# with (shown by objHistory())
.image_feat_attachments <- function(param, res) {
    c(list(param = param),
        if (length(res$weights)) list(weights = res$weights),
        if (length(res$py_versions)) list(py_versions = res$py_versions))
}
