# exportImageTiles(): tiles, masks and labels to one HDF5 file, laid out for
# row-major (Python) readers.

skip_if_not_installed("rhdf5")
skip_if_not_installed("tilework")

.export_fixture <- function(datatype = "INT1U", mx = 255) {
    set.seed(4)
    r <- terra::rast(nrows = 80, ncols = 100, nlyrs = 3,
        extent = c(0, 100, 0, 80),
        vals = round(runif(80 * 100 * 3) * mx))
    f <- tempfile(fileext = ".tif")
    terra::writeRaster(r, f, datatype = datatype)
    img <- createGiottoLargeImage(f, name = "he", use_rast_ext = TRUE,
        verbose = FALSE)
    xy <- cbind(c(20, 50, 80, 30, 70), c(20, 40, 60, 60, 15))
    sv <- terra::vect(lapply(seq_len(nrow(xy)), function(i) {
        terra::geom(terra::buffer(terra::vect(xy[i, , drop = FALSE]),
            width = 4 + i))
    }) |> do.call(what = rbind), type = "polygons")
    sv <- terra::buffer(terra::vect(xy), width = 4 + seq_len(nrow(xy)))
    sv$poly_ID <- paste0("c", seq_len(nrow(xy)))
    ids <- sv$poly_ID
    m <- matrix(1, 2, length(ids), dimnames = list(c("a", "b"), ids))
    g <- createGiottoObject(expression = m, verbose = FALSE)
    g <- setGiotto(g, createGiottoPolygon(sv, name = "cell",
        verbose = FALSE), verbose = FALSE)
    g <- setGiotto(g, img, verbose = FALSE)
    g <- addCellMetadata(g, new_metadata = data.table::data.table(
        cell_ID = ids, type = c("T", "B", "T", "tumour", "B"),
        score = seq(0.1, 0.5, by = 0.1)), by_column = TRUE,
        column_cell_ID = "cell_ID")
    list(g = g, img = img, sv = sv, ids = ids)
}

test_that("tiles and masks match imageTileApply, in Python's layout", {
    x <- .export_fixture()
    f <- tempfile(fileext = ".h5")
    man <- exportImageTiles(x$g, spat_unit = "cell", image_name = "he",
        file = f, tile_um = 15, labels = c("type", "score"),
        batch_size = 2L, block_px = 30L)
    expect_equal(man$cell_ID, x$ids)
    expect_equal(man$row, seq_along(x$ids))

    plan <- imageTilePlan(x$img, polygons = createGiottoPolygon(x$sv,
        verbose = FALSE), tile_um = 15, rgb = TRUE)
    ref_t <- ref_m <- NULL
    imageTileApply(plan, function(k, tiles, masks) {
        if (is.null(ref_t)) {
            ref_t <<- array(0L, c(length(plan$ids), dim(tiles)[-1]))
            ref_m <<- array(FALSE, c(length(plan$ids), dim(masks)[-1]))
        }
        ref_t[k, , , ] <<- tiles
        ref_m[k, , ] <<- masks
        NULL
    })
    # rhdf5 reads uint8 as raw
    t5 <- rhdf5::h5read(f, "tiles")
    storage.mode(t5) <- "integer"
    m5 <- rhdf5::h5read(f, "masks")
    storage.mode(m5) <- "integer"
    # rhdf5 reverses the dimensions of row-major files
    expect_equal(dim(t5), rev(dim(ref_t)))
    expect_equal(aperm(t5, 4:1), ref_t, ignore_attr = TRUE)
    expect_equal(aperm(m5, 3:1) == 1L, ref_m, ignore_attr = TRUE)
    expect_equal(as.vector(rhdf5::h5read(f, "cell_ids")), x$ids)
    expect_equal(as.vector(rhdf5::h5read(f, "labels/type")),
        c("T", "B", "T", "tumour", "B"))
    expect_equal(as.vector(rhdf5::h5read(f, "labels/score")),
        seq(0.1, 0.5, by = 0.1))
    a <- lapply(rhdf5::h5readAttributes(f, "/"), as.vector)
    expect_equal(a$tile_um, 15)
    expect_equal(a$image_name, "he")
    expect_equal(a$spat_unit, "cell")
    expect_true(a$rgb)
    ls <- rhdf5::h5ls(f)
    expect_equal(ls$dclass[ls$name == "tiles"], "INTEGER")
    expect_match(rhdf5::h5ls(f, datasetinfo = TRUE)$dim[ls$name == "tiles"],
        "^3 x")
    rhdf5::h5closeAll()
})

test_that("matrix labels, subsets and value types", {
    x <- .export_fixture(datatype = "INT2U", mx = 4000)
    props <- matrix(runif(10), 5, 2, dimnames = list(rev(x$ids),
        c("T", "tumour")))
    f <- tempfile(fileext = ".h5")
    man <- exportImageTiles(x$g, spat_unit = "cell", image_name = "he",
        file = f, tile_um = 10, channels = 2L, mask = FALSE,
        cell_ids = x$ids[c(2, 4)],
        labels = list(props = props, meta = data.frame(cell_ID = x$ids,
            grade = factor(c("a", "b", "a", "b", "c")))))
    expect_equal(man$cell_ID, x$ids[c(2, 4)])
    expect_equal(man$grade, c("b", "b"))
    p5 <- rhdf5::h5read(f, "labels/props")
    expect_equal(t(p5), unname(props[x$ids[c(2, 4)], ]))
    expect_equal(as.vector(rhdf5::h5readAttributes(f,
        "labels/props")$columns), c("T", "tumour"))
    ls <- rhdf5::h5ls(f, datasetinfo = TRUE)
    expect_false("masks" %in% ls$name)
    # 16-bit image: uint16 tiles with one channel
    t5 <- rhdf5::h5read(f, "tiles")
    expect_equal(dim(t5)[1L], 1L)
    expect_gt(max(t5), 255)
    rhdf5::h5closeAll()

    expect_error(exportImageTiles(x$g, spat_unit = "cell",
        image_name = "he", file = f, tile_um = 10), "exists")
    expect_error(exportImageTiles(x$g, spat_unit = "cell",
        image_name = "he", file = tempfile(fileext = ".h5"), tile_um = 10,
        labels = "nope"), "not cell metadata")
})

test_that("RGB tiles of a 16-bit image are uint8, as for image models", {
    x <- .export_fixture(datatype = "INT2U", mx = 60000)
    f <- tempfile(fileext = ".h5")
    exportImageTiles(x$g, spat_unit = "cell", image_name = "he", file = f,
        tile_um = 9, mask = FALSE)
    ls <- rhdf5::h5ls(f, datasetinfo = TRUE)
    expect_match(ls$dclass[ls$name == "tiles"], "INTEGER")
    t5 <- rhdf5::h5read(f, "tiles")
    if (is.raw(t5)) t5 <- array(as.integer(t5), dim(t5))
    expect_lte(max(t5), 255)
    expect_gt(max(t5), 200)
    expect_equal(as.vector(rhdf5::h5readAttributes(f, "/")$value_range),
        c(0, 65535))
    # the same tiles as imageTileApply() gives a model
    plan <- imageTilePlan(x$img, polygons = getPolygonInfo(x$g, "cell"),
        tile_um = 9, rgb = TRUE)
    ref <- imageTileApply(plan, function(k, tiles, masks) {
        tiles[order(k), , , , drop = FALSE]
    })[[1]]
    expect_equal(aperm(t5, 4:1), ref, ignore_attr = TRUE)
    rhdf5::h5closeAll()
})

test_that("labels are read from the metadata of the given feat_type", {
    x <- .export_fixture()
    g <- setGiotto(x$g, createExprObj(matrix(1, 2, 5,
        dimnames = list(c("f1", "f2"), x$ids)), name = "raw",
        spat_unit = "cell", feat_type = "image_emb", provenance = "cell"),
        verbose = FALSE)
    g <- addCellMetadata(g, spat_unit = "cell", feat_type = "image_emb",
        new_metadata = data.table::data.table(cell_ID = x$ids,
            img_clus = c(1L, 2L, 1L, 3L, 2L)), by_column = TRUE,
        column_cell_ID = "cell_ID")
    f <- tempfile(fileext = ".h5")
    expect_error(exportImageTiles(g, spat_unit = "cell", image_name = "he",
        file = f, tile_um = 10, labels = "img_clus"), "img_clus")
    man <- exportImageTiles(g, spat_unit = "cell", image_name = "he",
        file = f, tile_um = 10, labels = "img_clus", feat_type = "image_emb")
    expect_equal(man$img_clus, c(1L, 2L, 1L, 3L, 2L))
    expect_equal(as.vector(rhdf5::h5read(f, "labels/img_clus")),
        c(1L, 2L, 1L, 3L, 2L))
    rhdf5::h5closeAll()
})

test_that("a failed export leaves no file", {
    x <- .export_fixture()
    f <- tempfile(fileext = ".h5")
    local_mocked_bindings(.export_tile_attrs = function(...) stop("boom"))
    expect_error(exportImageTiles(x$g, spat_unit = "cell", image_name = "he",
        file = f, tile_um = 9), "boom")
    expect_false(file.exists(f))
})
