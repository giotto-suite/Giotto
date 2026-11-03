# image features ####
#
# Per-polygon features from an image, stored as the expression of the
# polygons' spatial unit so PCA, clustering, runWNN() or runNucleusDeconv()
# can use them. Built on the image machinery GiottoClass already has:
#   * giottoAffineImage: polygons are taken into the untransformed raster's
#     frame with affine(inv = TRUE); the raster itself is never resampled.
#   * per-channel intensities: calculateOverlap(<giottoPolygon>, <image>)
#     (exactextractr, coverage weighted, affine aware).
#   * shape: polygon geometry, in the object's units (microns).
#
# Providers are shaped like the param objects (`method` + `param` + `fun`)
# and come in three kinds:
#   "overlap"  intensity statistics through calculateOverlap()
#   "polygon"  fun(polys): from the polygons alone, no pixels
#   "tile"     fun(tiles, masks, um_per_px, polys): a square tile of the
#              image centred on each polygon, at the image's own resolution
#     tiles      numeric array, n x tile_px x tile_px x channels (for RGB:
#                0-255, white outside the image)
#     masks      logical array, n x tile_px x tile_px: the polygon's pixels
#     um_per_px  the image's resolution in the polygons' units
#     polys      the n polygons (SpatVector, polygon units)
#   returning an n x features matrix. A tile provider resizes and normalises
#   the tiles itself, since that is part of what its model expects.


#' @title Image features of polygons
#' @name calculateImageFeatures
#' @description
#' Compute features for every polygon of a spatial unit (cells, nuclei, or
#' tiles from [tessellate()]) from a Giotto image, and store them as the
#' expression of that spatial unit (features by polygons). Downstream they
#' are used like any other expression: [runPCA()], clustering, [runWNN()]
#' together with RNA, or [runNucleusDeconv()].
#'
#' Works on `giottoLargeImage` and `giottoAffineImage`. An affine image is
#' read through its transform: the polygons are mapped into the image's own
#' pixel frame, so pixels are never resampled.
#' @param gobject giotto object
#' @param spat_unit spatial unit (e.g. "cell"); its polygons are featurised
#' @param image_name name of the image (`giottoLargeImage` or
#'   `giottoAffineImage`). Not needed for `method = "morphology"`.
#' @param method the feature provider:
#'   * `"intensity"` (default): mean intensity of each channel within each
#'     polygon, weighted by the fraction of each pixel the polygon covers
#'     ([calculateOverlap()] with `fun = "mean"`). Any number of channels,
#'     e.g. multiplex immunofluorescence or H&E.
#'   * `"morphology"`: shape of each polygon in the object's units: area,
#'     perimeter, circularity (\eqn{4 \pi A / P^2}) and elongation (square
#'     root of the ratio of the eigenvalues of the vertex covariance).
#'   * `"uni2"`: UNI2-h, a pathology foundation model (Chen et al. 2024),
#'     through Python. Each tile is resized to 224 px (bicubic), and the
#'     model's last-layer patch tokens are averaged over the polygon's mask,
#'     weighted by the mask's area in each patch. 1536 features. Needs an
#'     RGB image, `torch`, `timm` and `Pillow`, and access to the gated
#'     `MahmoodLab/UNI2-h` model on Hugging Face.
#'   * a function `function(tiles, masks, um_per_px, polys)` returning a
#'     polygons by features matrix (see Details).
#' @param channels image channels (layer names or indices) to use. `NULL`
#'   (default) uses all channels for `"intensity"` and, for tile providers,
#'   the image as RGB (a single channel is repeated, only the first three of
#'   more are used).
#' @param tile_um numeric. side of the tile for tile providers, in the
#'   polygons' units (microns)
#' @param feat_type feature type to store the features under. `NULL`
#'   (default) uses `"image_<method>"` (`"image_custom"` for a function), so
#'   features of different methods do not mix.
#' @param name name of the expression values (default `"raw"`)
#' @param add_centroids logical. Add the polygons' centroids as spatial
#'   locations of `spat_unit` when it has none, so spatial functions and
#'   [runNucleusDeconv()] can use the features right away.
#' @param python_env Python environment for `"uni2"`, as for
#'   [doStardistSegmentation()]
#' @param block_px integer. tiles are cut from blocks of about this many
#'   image pixels square, so the image is never read whole.
#' @param batch_size integer. tiles per call of the provider
#' @param verbose be verbose
#' @returns the giotto object with expression `name` of `spat_unit` and
#'   `feat_type`. Its `misc` slot holds how it was made (method, image,
#'   channels, resolution, tile size, provider parameters), and the call is
#'   recorded in the object's parameters.
#' @details
#' **Resolution.** Microns per pixel come from the image: the raster's
#' resolution for a `giottoLargeImage` (whose extent is in the object's
#' units), times the scale of the transform for a `giottoAffineImage`. Tile
#' providers need square pixels in the object's frame, so an affine with
#' shear or unequal x and y scale (more than 1%) is an error for them.
#'
#' **Tile providers.** A function given as `method` is called for each batch
#' of polygons with `tiles` (numeric array, polygons x pixels x pixels x
#' channels; with `channels = NULL`, RGB 0-255, white outside the image),
#' `masks` (logical array, polygons x pixels x pixels), `um_per_px` (the
#' image's resolution) and `polys` (the polygons, a `SpatVector`). Tiles are
#' at the image's own resolution, centred on the pixel that holds the
#' polygon's centroid, with an odd side so that pixel is the centre.
#'
#' Polygons outside the image get `NA` intensities (with a warning) and
#' white tiles.
#' @seealso [runNucleusDeconv()], [calculateOverlap()]
#' @examples
#' \dontrun{
#' g <- calculateImageFeatures(g, spat_unit = "cell", image_name = "dapi")
#' g <- runPCA(g, spat_unit = "cell", feat_type = "image_intensity",
#'     expression_values = "raw", feats_to_use = NULL, center = TRUE)
#' }
#' @md
#' @export
calculateImageFeatures <- function(gobject,
        spat_unit,
        image_name = NULL,
        method = c("intensity", "morphology", "uni2"),
        channels = NULL,
        tile_um = 112,
        feat_type = NULL,
        name = "raw",
        add_centroids = TRUE,
        python_env = NULL,
        block_px = 2048L,
        batch_size = 64L,
        verbose = NULL) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_character(spat_unit, len = 1L)
    checkmate::assert_character(name, len = 1L)
    checkmate::assert_number(tile_um, lower = 0)
    checkmate::assert_flag(add_centroids)
    provider <- .img_provider(method, python_env = python_env)
    feat_type <- feat_type %null% paste0("image_", provider$method)

    polys <- getPolygonInfo(gobject, name = spat_unit,
        return_giottoPolygon = TRUE, verbose = FALSE)
    recipe <- list(method = provider$method, param = provider$param)

    if (provider$kind == "polygon") {
        feats <- provider$fun(polys[])
        rownames(feats) <- polys[]$poly_ID
    } else {
        if (is.null(image_name)) {
            stop("[calculateImageFeatures] method '", provider$method,
                "' needs an image_name.", call. = FALSE)
        }
        img <- getGiottoImage(gobject, name = image_name)
        img <- .img_channels(img, channels)
        um_per_px <- .img_um_per_px(img)
        recipe <- c(recipe, list(image = image_name, image_class = class(img),
            channels = names(img@raster_object), um_per_px = um_per_px))
        if (inherits(img, "giottoAffineImage")) {
            recipe$affine <- img@affine$affine
        }
        if (provider$kind == "overlap") {
            feats <- .img_intensity(polys, img, verbose = verbose)
        } else {
            tile_px <- .img_tile_px(tile_um, .img_square_px(um_per_px))
            recipe <- c(recipe, list(tile_um = tile_um, tile_px = tile_px))
            feats <- .img_features(polys, img, provider,
                um_per_px = mean(um_per_px), tile_px = tile_px,
                rgb = is.null(channels), block_px = block_px,
                batch_size = batch_size, verbose = verbose)
        }
    }

    ex <- createExprObj(t(feats),
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = spat_unit,
        misc = recipe
    )
    gobject <- setGiotto(gobject, ex, verbose = verbose)

    if (add_centroids && is.null(list_spatial_locations_names(gobject,
            spat_unit = spat_unit))) {
        gobject <- addSpatialCentroidLocations(gobject, poly_info = spat_unit,
            verbose = FALSE)
    }

    update_giotto_params(gobject, description = "_image_features")
}


# providers ####

.img_provider <- function(method = c("intensity", "morphology", "uni2"),
        python_env = NULL) {
    if (is.function(method)) {
        return(list(method = "custom", kind = "tile", param = list(),
            fun = method))
    }
    method <- match.arg(method)
    switch(method,
        "intensity" = list(method = "intensity", kind = "overlap",
            param = list(fun = "mean"), fun = NULL),
        "morphology" = .img_provider_morphology(),
        "uni2" = .img_provider_uni2(python_env = python_env)
    )
}

# UNI2-h through reticulate. The model is loaded once per session, on the
# first batch.
.img_provider_uni2 <- function(python_env = NULL) {
    mod <- NULL
    list(
        method = "uni2",
        kind = "tile",
        param = list(model = "hf-hub:MahmoodLab/UNI2-h",
            python_env = python_env),
        fun = function(tiles, masks, um_per_px, polys) {
            if (dim(tiles)[4L] != 3L) {
                stop("[calculateImageFeatures] uni2 needs 3 (RGB) channels.",
                    call. = FALSE)
            }
            if (is.null(mod)) {
                set_giotto_python_path(python_env)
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
    )
}

# Shape from the polygons, in their own (planar) units.
.img_provider_morphology <- function() {
    list(
        method = "morphology",
        kind = "polygon",
        param = list(),
        fun = function(polys) {
            polys <- .img_planar(polys)
            area <- terra::expanse(polys, transform = FALSE)
            perim <- terra::perim(polys)
            elong <- vapply(seq_len(nrow(polys)), function(i) {
                # vertices once each (a ring repeats its first at the end)
                xy <- unique(terra::geom(polys[i])[, c("x", "y"), drop = FALSE])
                if (nrow(xy) < 3L) return(NA_real_)
                ev <- eigen(stats::cov(xy), symmetric = TRUE,
                    only.values = TRUE)$values
                sqrt(max(ev[1L], 0) / max(ev[2L], 1e-12))
            }, numeric(1L))
            out <- cbind(area, perim, 4 * pi * area / pmax(perim, 1e-12)^2,
                elong)
            colnames(out) <- c("area", "perimeter", "circularity",
                "elongation")
            out
        }
    )
}


# image frame ####

# Keep only `channels` (layer names or indices) of the image. The raster slot
# is replaced directly: the image's other slots (extent, affine) stay valid
# and nothing is resampled.
.img_channels <- function(img, channels = NULL) {
    if (!inherits(img, c("giottoLargeImage", "giottoAffineImage"))) {
        stop("[calculateImageFeatures] the image must be a giottoLargeImage ",
            "or a giottoAffineImage.", call. = FALSE)
    }
    r <- img@raster_object
    nms <- names(r)
    if (is.null(nms) || anyDuplicated(nms) || !all(nzchar(nms))) {
        nms <- sprintf("channel_%d", seq_len(terra::nlyr(r)))
        names(r) <- nms
    }
    if (!is.null(channels)) {
        idx <- if (is.numeric(channels)) {
            as.integer(channels)
        } else {
            match(channels, nms)
        }
        if (anyNA(idx) || any(idx < 1L | idx > length(nms))) {
            stop("[calculateImageFeatures] channels not in the image: ",
                toString(channels[is.na(idx) | idx < 1L | idx > length(nms)]),
                ". It has: ", toString(nms), call. = FALSE)
        }
        r <- r[[idx]]
    }
    img@raster_object <- r
    img
}

# Microns (object units) per image pixel along the image's x and y axes:
# the singular values of the map from raster pixels to the object frame.
# For a giottoLargeImage that is the raster's resolution (its extent is in
# object units); a giottoAffineImage adds its transform's linear part,
# stored in the column-vector layout (`p' = A %*% p`).
.img_um_per_px <- function(img) {
    res <- terra::res(img@raster_object)
    if (!inherits(img, "giottoAffineImage")) return(c(x = res[1L], y = res[2L]))
    lin <- img@affine$affine[1:2, 1:2] %*% diag(res, 2L)
    d <- svd(lin)$d
    # singular values are sorted, not per axis: order them by the axes the
    # columns of `lin` (pixel x and y) mostly map to
    if (sqrt(sum(lin[, 1L]^2)) >= sqrt(sum(lin[, 2L]^2))) {
        c(x = d[1L], y = d[2L])
    } else {
        c(x = d[2L], y = d[1L])
    }
}

# Tiles are square in pixels, so pixels must be square in the object frame:
# no shear and equal x and y scale (within 1%).
.img_square_px <- function(um_per_px, tol = 0.01) {
    if (abs(um_per_px[[1L]] / um_per_px[[2L]] - 1) > tol) {
        stop(sprintf(paste(
            "[calculateImageFeatures] tiles need square pixels, but the",
            "image's pixels are %.4g x %.4g in the object's units (unequal",
            "scale or shear in its transform)."),
            um_per_px[[1L]], um_per_px[[2L]]), call. = FALSE)
    }
    mean(um_per_px)
}

# odd tile side in pixels, so the centroid's pixel is the centre
.img_tile_px <- function(tile_um, um_per_px) {
    tn <- max(1L, as.integer(round(tile_um / um_per_px)))
    if (tn %% 2L == 0L) tn <- tn + 1L
    tn
}

# The image's raster and the polygons in the raster's frame.
.img_frame <- function(polys, img) {
    pr <- if (inherits(img, "giottoAffineImage")) {
        affine(polys, img@affine, inv = TRUE)[]
    } else {
        polys[]
    }
    list(raster = img@raster_object, polys = pr)
}

# Polygon coordinates are planar (microns or pixels): say so, so terra
# measures them as such and does not warn about a missing CRS.
.img_planar <- function(sv) {
    if (!nzchar(terra::crs(sv))) terra::crs(sv) <- "local"
    sv
}


# intensity ####

# Mean of each channel within each polygon (coverage weighted), through
# calculateOverlap(), which reads affine images through their transform.
# A polygons x channels matrix, rows named by polygon ID.
.img_intensity <- function(polys, img, verbose = NULL) {
    ov <- calculateOverlap(polys, img, name_overlap = ".img_features",
        fun = "mean", progress = isTRUE(verbose), verbose = FALSE)
    odt <- ov@overlaps$intensity[[".img_features"]]
    dt <- odt[]
    ids <- polys[]$poly_ID
    m <- as.matrix(dt[, -1L])
    rownames(m) <- dt$poly_ID
    m <- m[match(ids, rownames(m)), , drop = FALSE]
    rownames(m) <- ids
    m[is.nan(m)] <- NA_real_
    n_na <- sum(!stats::complete.cases(m))
    if (n_na > 0L) {
        warning(sprintf(paste(
            "[calculateImageFeatures] %d of %d polygons have no image pixels",
            "(outside the image); their intensities are NA."), n_na,
            length(ids)), call. = FALSE)
    }
    m
}


# tiles ####

# Features of every polygon of `polys` (giottoPolygon) from `img` through a
# tile provider: a polygons x features matrix, rows named by polygon ID.
.img_features <- function(polys, img, provider, um_per_px, tile_px,
        rgb = TRUE, block_px = 2048L, batch_size = 64L, verbose = NULL) {
    fr <- .img_frame(polys, img)
    r <- fr$raster
    pr <- fr$polys
    tn <- tile_px
    half <- tn %/% 2L
    nch <- if (rgb) 3L else terra::nlyr(r)
    ids <- polys[]$poly_ID
    vmsg(.v = verbose, sprintf(
        "[calculateImageFeatures] %d polygons, tiles of %d px (%.3g per px)",
        length(ids), tn, um_per_px))

    xy <- terra::crds(terra::centroids(pr))
    row <- terra::rowFromY(r, xy[, 2L])
    col <- terra::colFromX(r, xy[, 1L])
    # a centroid outside the image: the nearest edge pixel, the tile is
    # mostly white
    row[is.na(row)] <- ifelse(xy[is.na(row), 2L] > terra::ymax(r), 1L,
        terra::nrow(r))
    col[is.na(col)] <- ifelse(xy[is.na(col), 1L] < terra::xmin(r), 1L,
        terra::ncol(r))
    pr$.idx <- seq_along(ids)

    block <- paste((row - 1L) %/% block_px, (col - 1L) %/% block_px)
    out <- NULL
    for (b in split(seq_along(ids), block)) {
        cv <- .img_canvas(r, pr, rows = range(row[b]) + c(-half, half),
            cols = range(col[b]) + c(-half, half), rgb = rgb)
        for (s0 in seq(1L, length(b), by = batch_size)) {
            k <- b[s0:min(s0 + batch_size - 1L, length(b))]
            tiles <- array(if (rgb) 0L else 0, c(length(k), tn, tn, nch))
            masks <- array(FALSE, c(length(k), tn, tn))
            for (j in seq_along(k)) {
                rr <- row[k[j]] - cv$row0 + seq(-half, half)
                cc <- col[k[j]] - cv$col0 + seq(-half, half)
                tiles[j, , , ] <- cv$px[rr, cc, , drop = FALSE]
                masks[j, , ] <- cv$lab[rr, cc] == k[j]
            }
            f <- provider$fun(tiles, masks, um_per_px, polys[][k])
            if (is.null(out)) {
                out <- matrix(NA_real_, length(ids), ncol(f),
                    dimnames = list(ids, colnames(f) %null%
                        paste0("f", seq_len(ncol(f)))))
            }
            out[k, ] <- f
        }
    }
    out
}

# Pixels rows[1]:rows[2] x cols[1]:cols[2] of the image and the polygons
# rasterised on the same grid (label = .idx, 0 = none). With `rgb`, the
# image as RGB (one channel repeated, the first three of more) and white
# outside it; otherwise all channels and NA outside it.
.img_canvas <- function(r, pr, rows, cols, rgb = TRUE) {
    nr <- rows[2L] - rows[1L] + 1L
    nc <- cols[2L] - cols[1L] + 1L
    nch <- if (rgb) 3L else terra::nlyr(r)
    # RGB stays integer: half the memory of doubles in every tile copy
    fill <- if (rgb) 255L else NA_real_
    px <- array(fill, c(nr, nc, nch))
    lab <- matrix(0L, nr, nc)
    ri <- max(rows[1L], 1L):min(rows[2L], terra::nrow(r))
    ci <- max(cols[1L], 1L):min(cols[2L], terra::ncol(r))
    if (length(ri) && length(ci) && rows[2L] >= 1L && cols[2L] >= 1L &&
            rows[1L] <= terra::nrow(r) && cols[1L] <= terra::ncol(r)) {
        e <- terra::ext(r, cells = terra::cellFromRowCol(r,
            c(ri[1L], ri[length(ri)]), c(ci[1L], ci[length(ci)])))
        sub <- terra::crop(r, e)
        a <- terra::as.array(sub)
        if (rgb) {
            a[is.na(a)] <- 255
            a <- switch(as.character(dim(a)[3L]),
                "1" = a[, , c(1L, 1L, 1L), drop = FALSE],
                "3" = a,
                a[, , 1:3, drop = FALSE])
            a <- round(a)
            storage.mode(a) <- "integer"
        }
        px[ri - rows[1L] + 1L, ci - cols[1L] + 1L, ] <- a
        hit <- terra::relate(pr, terra::as.polygons(e), "intersects")[, 1L]
        if (any(hit)) {
            lr <- terra::rasterize(pr[hit], sub[[1L]], field = ".idx",
                background = 0)
            lab[ri - rows[1L] + 1L, ci - cols[1L] + 1L] <-
                terra::as.matrix(lr, wide = TRUE)
        }
    }
    list(px = px, lab = lab, row0 = rows[1L] - 1L, col0 = cols[1L] - 1L)
}
