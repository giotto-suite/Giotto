# exportImageTiles ####
#
# Training data for image models: a tile centred on every polygon, its mask
# and per-polygon labels (cluster, cell type, deconvolution proportions),
# written to one HDF5 file a Python data loader reads directly. The tiles
# come from GiottoClass::imageTilePlan() / imageTileApply() (tilework
# batched window reads), the same tiles calculateImageEmbedding() embeds,
# so a model trained on the export sees what Giotto later feeds it.

#' @title Export image tiles for training
#' @md
#' @name exportImageTiles
#' @description
#' Write a tile centred on each polygon of a spatial unit, its polygon
#' mask, and labels from the giotto object to one HDF5 file: training data
#' for image models (fine-tuning a foundation model, training a cell-type
#' classifier on labels from expression). Tiles are cut in batches with one
#' image read per block of nearby tiles, so memory does not depend on the
#' number of polygons.
#'
#' The datasets are laid out for row-major readers (h5py, PyTorch):
#' * `tiles`: `(n, tile_px, tile_px, channels)`; row 1 of a tile is its
#'   top. RGB tiles (`channels = NULL`) are `uint8` 0-255, rescaled from the
#'   image's [GiottoClass::imageValueRange()] exactly as for
#'   [calculateImageEmbedding()], so training and inference tiles match.
#'   Selected channels keep the image's values: `uint8` for 8-bit images,
#'   `uint16` for 16-bit images, else `float32`.
#' * `masks`: `(n, tile_px, tile_px)`, `uint8` (1 inside the polygon)
#' * `cell_ids`, `x`, `y`: polygon IDs and centroids (object frame)
#' * `labels/<name>`: one dataset per label, `(n,)`, or `(n, k)` for a
#'   matrix label such as cell type proportions (column names in the
#'   dataset's `columns` attribute)
#'
#' File attributes record the provenance: image name and file, channels,
#' `tile_um`, `tile_px`, `um_per_px` (map units per tile pixel),
#' `value_range` (the image's value range),
#' `physical_um_per_px` (from [GiottoClass::imageMetadata()] when known),
#' spatial unit, creation time and package versions. In R, read it with
#' `rhdf5::h5read()` (dimensions are reversed relative to Python).
#' @param gobject giotto object
#' @param spat_unit spatial unit whose polygons are tiled
#' @param image_name name of the image to cut tiles from
#' @param file character. Path of the `.h5` file to write.
#' @param tile_um numeric. Tile side, in the polygons' units (microns).
#'   `NULL`: 112, as for [calculateImageEmbedding()].
#' @param channels image layers (names or indices). `NULL` (default): the
#'   image as RGB (a single channel is repeated, only the first three of
#'   more are used).
#' @param labels labels to store with the tiles: `NULL`, a character vector
#'   of cell metadata columns of `spat_unit`, a data.frame with a `cell_ID`
#'   column (its other columns are the labels), or a named list of such
#'   data.frames and numeric matrices with cell IDs as row names (stored as
#'   `(n, k)`). Polygons without a label get `NA`.
#' @param feat_type feature type whose cell metadata holds the `labels`
#'   columns (default: the object's default for `spat_unit`), e.g.
#'   `"image_uni2"` for clusters of an image embedding.
#' @param cell_ids character. Polygons to export (default all).
#' @param mask logical. Write the masks.
#' @param batch_size integer. Tiles cut per batch. `NULL`: 64.
#' @param block_px integer. Tiles whose centres fall in one `block_px`
#'   square are cut from one window read. `NULL`: 2048.
#' @param compression integer 0-9. gzip level of the tile and mask
#'   datasets.
#' @param overwrite logical. Replace an existing `file`.
#' @param verbose be verbose
#' @returns Invisibly, a data.table manifest: `cell_ID`, `row` (1-based row
#'   in the datasets), `x`, `y` and the scalar labels.
#' @seealso [calculateImageEmbedding()], [GiottoClass::imageTilePlan()]
#' @examples
#' g <- GiottoData::loadGiottoMini("vizgen")
#' f <- tempfile(fileext = ".h5")
#' exportImageTiles(g, spat_unit = "aggregate", image_name = "dapi_z0",
#'     file = f, tile_um = 20, channels = 1, labels = "leiden_clus")
#' rhdf5::h5ls(f)
#' @export
exportImageTiles <- function(gobject, spat_unit = NULL, image_name, file,
    tile_um = NULL, channels = NULL, labels = NULL, feat_type = NULL,
    cell_ids = NULL, mask = TRUE, batch_size = NULL, block_px = NULL,
    compression = 4L, overwrite = FALSE, verbose = NULL) {
    package_check("rhdf5", repository = "Bioc")
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_string(image_name)
    checkmate::assert_string(file, pattern = "\\.(h5|hdf5)$")
    checkmate::assert_directory_exists(dirname(file))
    d <- .image_tile_defaults
    tile_um <- tile_um %null% d$tile_um
    batch_size <- batch_size %null% d$batch_size
    block_px <- block_px %null% d$block_px
    checkmate::assert_number(tile_um, lower = 0)
    checkmate::assert_flag(mask)
    checkmate::assert_int(compression, lower = 0L, upper = 9L)
    checkmate::assert_flag(overwrite)
    if (file.exists(file)) {
        if (!overwrite) {
            stop("[exportImageTiles] ", file, " exists; use overwrite = TRUE",
                call. = FALSE)
        }
        unlink(file)
    }
    spat_unit <- set_default_spat_unit(gobject = gobject,
        spat_unit = spat_unit)

    polys <- getPolygonInfo(gobject, name = spat_unit,
        return_giottoPolygon = TRUE)
    if (!is.null(cell_ids)) {
        keep <- polys[]$poly_ID %in% cell_ids
        if (!any(keep)) {
            stop("[exportImageTiles] none of `cell_ids` are polygons of '",
                spat_unit, "'", call. = FALSE)
        }
        polys <- polys[keep]
    }
    img <- getGiottoImage(gobject, name = image_name)
    plan <- imageTilePlan(img, polygons = polys, tile_um = tile_um,
        channels = channels, rgb = is.null(channels))
    ids <- plan$ids
    n <- length(ids)
    tp <- plan$tile_px
    nch <- if (isTRUE(plan$rgb)) 3L else length(plan$lyr)
    lab <- .export_tile_labels(gobject, spat_unit, labels, ids,
        feat_type = feat_type)
    vmsg(.v = verbose, sprintf(
        "[exportImageTiles] %d tiles of %d px (%g per px), %d channel(s)",
        n, tp, plan$um_per_px, nch))

    # tiles: RGB as the 0-255 uint8 that image models get; other channels
    # keep the image's own integer type
    h5type <- .export_tile_type(img, rgb = isTRUE(plan$rgb))
    rhdf5::h5createFile(file)
    # a failed export leaves no partial file behind
    done <- FALSE
    on.exit(if (!done) unlink(file), add = TRUE)
    chunk_n <- 1L
    rhdf5::h5createDataset(file, "tiles", dims = c(nch, tp, tp, n),
        H5type = h5type$type, storage.mode = h5type$mode,
        chunk = c(nch, tp, tp, chunk_n), level = compression)
    if (mask) {
        rhdf5::h5createDataset(file, "masks", dims = c(tp, tp, n),
            H5type = "H5T_NATIVE_UINT8", storage.mode = "integer",
            chunk = c(tp, tp, chunk_n), level = compression)
    }
    imageTileApply(plan, batch_size = batch_size, block = block_px,
        FUN = function(k, tiles, masks) {
            o <- order(k)
            k <- k[o]
            tiles <- tiles[o, , , , drop = FALSE]
            if (anyNA(tiles)) tiles[is.na(tiles)] <- plan$fill %null% 0
            if (identical(h5type$mode, "integer")) {
                tiles <- round(tiles)
                storage.mode(tiles) <- "integer"
            }
            # R array (n, row, col, ch) -> h5 (ch, col, row, n), which
            # row-major readers see as (n, row, col, ch)
            rhdf5::h5write(aperm(tiles, 4:1), file, "tiles",
                index = list(NULL, NULL, NULL, k))
            if (mask) {
                m <- masks[o, , , drop = FALSE]
                storage.mode(m) <- "integer"
                rhdf5::h5write(aperm(m, 3:1), file, "masks",
                    index = list(NULL, NULL, k))
            }
            NULL
        })

    cen <- terra::geom(terra::centroids(polys[][match(ids,
        polys[]$poly_ID)]))
    rhdf5::h5write(as.character(ids), file, "cell_ids")
    rhdf5::h5write(cen[, "x"], file, "x")
    rhdf5::h5write(cen[, "y"], file, "y")
    if (length(lab)) {
        rhdf5::h5createGroup(file, "labels")
        for (nm in names(lab)) .export_write_label(file, nm, lab[[nm]])
    }
    .export_tile_attrs(file, list(
        image_name = image_name,
        image_file = imageFile(img) %null% "",
        channels = plan$channels %null% names(img[])[seq_len(nch)],
        rgb = isTRUE(plan$rgb),
        # pixel values of the image that 0 and 255 (RGB tiles) or the stored
        # values stand for
        value_range = imageValueRange(img),
        spat_unit = spat_unit,
        tile_um = tile_um,
        tile_px = tp,
        um_per_px = plan$um_per_px,
        physical_um_per_px = imageMetadata(img)$um_per_px %null% NA_real_,
        created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
        giotto_version = as.character(utils::packageVersion("Giotto")),
        giottoclass_version = as.character(
            utils::packageVersion("GiottoClass"))
    ))
    done <- TRUE

    manifest <- data.table::data.table(cell_ID = ids, row = seq_len(n),
        x = cen[, "x"], y = cen[, "y"])
    for (nm in names(lab)) {
        if (is.null(dim(lab[[nm]]))) manifest[[nm]] <- lab[[nm]]
    }
    invisible(manifest)
}

# HDF5 type of the exported tiles: uint8 for RGB tiles (rescaled to 0-255 by
# imageTilePlan()), else the file's own integer type when it has one (uint8,
# uint16), else float32
.export_tile_type <- function(img, rgb = FALSE) {
    dt <- unique(terra::datatype(img[]))
    if (rgb || (length(dt) && all(dt == "INT1U"))) {
        return(list(type = "H5T_NATIVE_UINT8", mode = "integer"))
    }
    if (length(dt) && all(dt %in% c("INT1U", "INT2U"))) {
        return(list(type = "H5T_NATIVE_UINT16", mode = "integer"))
    }
    list(type = "H5T_NATIVE_FLOAT", mode = "double")
}

# Labels as a named list aligned to `ids`: vectors (from metadata columns
# or data.frame columns) and matrices (rows = ids).
.export_tile_labels <- function(gobject, spat_unit, labels, ids,
    feat_type = NULL) {
    if (is.null(labels)) return(list())
    align_df <- function(df) {
        df <- data.table::as.data.table(df)
        if (!"cell_ID" %in% names(df)) {
            stop("[exportImageTiles] a label data.frame needs a cell_ID ",
                "column", call. = FALSE)
        }
        i <- match(ids, df$cell_ID)
        cols <- setdiff(names(df), "cell_ID")
        stats::setNames(lapply(cols, function(cl) {
            v <- df[[cl]][i]
            if (is.factor(v)) as.character(v) else v
        }), cols)
    }
    if (is.character(labels)) {
        meta <- getCellMetadata(gobject, spat_unit = spat_unit,
            feat_type = feat_type, output = "data.table")
        miss <- setdiff(labels, names(meta))
        if (length(miss)) {
            stop("[exportImageTiles] not cell metadata columns: ",
                toString(miss), call. = FALSE)
        }
        return(align_df(meta[, c("cell_ID", labels), with = FALSE]))
    }
    if (is.data.frame(labels)) return(align_df(labels))
    checkmate::assert_list(labels, names = "unique")
    out <- list()
    for (nm in names(labels)) {
        l <- labels[[nm]]
        if (is.data.frame(l)) {
            out <- c(out, align_df(l))
        } else if (is.matrix(l) && is.numeric(l)) {
            if (is.null(rownames(l))) {
                stop("[exportImageTiles] label matrix '", nm, "' needs cell ",
                    "IDs as row names", call. = FALSE)
            }
            m <- l[match(ids, rownames(l)), , drop = FALSE]
            rownames(m) <- NULL
            out[[nm]] <- m
        } else {
            stop("[exportImageTiles] label '", nm, "' must be a data.frame ",
                "with cell_ID or a numeric matrix", call. = FALSE)
        }
    }
    out
}

.export_write_label <- function(file, nm, v) {
    path <- paste0("labels/", nm)
    if (is.matrix(v)) {
        # (n, k) for row-major readers
        rhdf5::h5write(t(v), file, path)
        if (!is.null(colnames(v))) {
            fid <- rhdf5::H5Fopen(file)
            on.exit(rhdf5::H5Fclose(fid), add = TRUE)
            did <- rhdf5::H5Dopen(fid, path)
            on.exit(rhdf5::H5Dclose(did), add = TRUE, after = FALSE)
            rhdf5::h5writeAttribute(colnames(v), did, "columns")
        }
        return(invisible())
    }
    if (is.logical(v)) v <- as.integer(v)
    if (is.character(v)) v[is.na(v)] <- ""
    rhdf5::h5write(v, file, path)
}

.export_tile_attrs <- function(file, attrs) {
    fid <- rhdf5::H5Fopen(file)
    on.exit(rhdf5::H5Fclose(fid), add = TRUE)
    for (nm in names(attrs)) {
        rhdf5::h5writeAttribute(attrs[[nm]], fid, nm)
    }
}
