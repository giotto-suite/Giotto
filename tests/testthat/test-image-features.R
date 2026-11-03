# Tests for calculateImageFeatures(): intensity, morphology and tile
# providers, for plain and affine images, channel selection, resolution and
# where the result is stored. The UNI2-h provider needs Python and a gated
# model; its parity with the reference embeddings is checked outside the
# package tests.

# A 200 x 200 px RGB image (1 unit per px, or `res` units) with four discs of
# radius 8 (in px) in different colours, and the discs as polygons.
.img_fixture <- function(res = 1) {
    centres <- data.frame(x = c(40, 150, 60, 160), y = c(50, 40, 150, 160))
    cols <- rbind(c(200, 30, 30), c(30, 200, 30), c(30, 30, 200),
        c(120, 60, 180))
    r <- terra::rast(nrows = 200, ncols = 200, nlyrs = 3,
        extent = terra::ext(0, 200, 0, 200))
    names(r) <- c("red", "green", "blue")
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    v <- matrix(255, terra::ncell(r), 3)
    for (i in seq_len(nrow(centres))) {
        inside <- (xy[, 1] - centres$x[i])^2 + (xy[, 2] - centres$y[i])^2 <= 64
        v[inside, ] <- rep(cols[i, ], each = sum(inside))
    }
    terra::values(r) <- v
    terra::ext(r) <- terra::ext(0, 200 * res, 0, 200 * res)
    disc <- data.table::data.table(circleVertices(8 * res, 60))
    polys <- polyStamp(disc, data.table::data.table(cell_ID = paste0("n", 1:4),
        sdimx = centres$x * res, sdimy = centres$y * res), verbose = FALSE)
    g <- gwith_options(list(giotto.verbose = FALSE, giotto.use_conda = FALSE,
            giotto.no_python_warn = TRUE), {
        g <- createGiottoObject(expression = matrix(1, 1, 1,
            dimnames = list("x", "dummy")), verbose = FALSE)
        g <- setGiotto(g, createGiottoPolygon(polys, name = "nucleus",
            verbose = FALSE), verbose = FALSE)
        img <- createGiottoLargeImage(r, name = "he", use_rast_ext = TRUE,
            verbose = FALSE)
        addGiottoLargeImage(g, list(img))
    })
    list(g = g, cols = cols, centres = centres, res = res)
}

# The fixture with the image and polygons rotated and scaled alike, the
# image as a giottoAffineImage "he_affine".
.img_fixture_affine <- function(lin) {
    f <- .img_fixture()
    img <- getGiottoImage(f$g, name = "he")
    aimg <- affine(img, lin)
    objName(aimg) <- "he_affine"
    g <- addGiottoLargeImage(f$g, list(aimg))
    poly <- getPolygonInfo(g, name = "nucleus", return_giottoPolygon = TRUE)
    f$g <- setGiotto(g, affine(poly, lin), verbose = FALSE)
    f
}

.rot <- function(a = 0.3, s = 2) {
    matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2) * s
}

# custom provider: the centre pixel's colour, the mask at the centre, the
# mask's size and the tile side
.centre_provider <- function(tiles, masks, um_per_px, polys) {
    h <- (dim(tiles)[2] + 1) / 2
    cbind(r = tiles[, h, h, 1], g = tiles[, h, h, 2], b = tiles[, h, h, 3],
        in_mask = masks[, h, h], mask_px = apply(masks, 1, sum),
        side = dim(tiles)[2], um_per_px = um_per_px)
}

.feats <- function(g, feat_type, values = "raw") {
    t(as.matrix(getExpression(g, spat_unit = "nucleus", feat_type = feat_type,
        values = values, output = "matrix")))
}

test_that("tiles are centred on each polygon and its mask", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        method = .centre_provider, tile_um = 40, block_px = 64L,
        batch_size = 3L)
    m <- .feats(g, "image_custom")
    expect_identical(rownames(m), paste0("n", 1:4))
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
    expect_true(all(m[, "in_mask"] == 1))
    expect_true(all(abs(m[, "mask_px"] - pi * 64) < 0.15 * pi * 64))
    expect_true(all(m[, "side"] == 41))
    expect_true(all(m[, "um_per_px"] == 1))
})

test_that("tiles use the image's resolution in microns", {
    f <- .img_fixture(res = 0.5)
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        method = .centre_provider, tile_um = 20)
    m <- .feats(g, "image_custom")
    expect_true(all(m[, "um_per_px"] == 0.5))
    expect_true(all(m[, "side"] == 41))
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
})

test_that("an affine image is read through its transform", {
    f <- .img_fixture_affine(.rot())
    expect_s4_class(getGiottoImage(f$g, name = "he_affine"),
        "giottoAffineImage")
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he_affine", method = .centre_provider, tile_um = 80)
    m <- .feats(g, "image_custom")
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
    expect_true(all(m[, "in_mask"] == 1))
    expect_equal(unname(m[, "um_per_px"]), rep(2, 4), tolerance = 1e-9)
    expect_true(all(m[, "side"] == 41))
})

test_that("resolution comes from the transform, per axis", {
    f <- .img_fixture()
    img <- getGiottoImage(f$g, name = "he")
    expect_equal(.img_um_per_px(img), c(x = 1, y = 1))
    expect_equal(.img_um_per_px(affine(img, .rot(1.1, 0.25))),
        c(x = 0.25, y = 0.25), tolerance = 1e-9)
    # a flip keeps the resolution positive
    expect_equal(.img_um_per_px(affine(img, diag(c(-0.5, 0.5)))),
        c(x = 0.5, y = 0.5), tolerance = 1e-9)
    expect_equal(.img_um_per_px(affine(img, diag(c(2, 0.5)))),
        c(x = 2, y = 0.5), tolerance = 1e-9)
    # tiles need square pixels; intensity does not
    f2 <- .img_fixture_affine(diag(c(2, 1)))
    expect_error(calculateImageFeatures(f2$g, spat_unit = "nucleus",
        image_name = "he_affine", method = .centre_provider),
        "square pixels")
    expect_no_error(calculateImageFeatures(f2$g, spat_unit = "nucleus",
        image_name = "he_affine", method = "intensity"))
})

test_that("intensity is the mean of each channel within each polygon", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he")
    m <- .feats(g, "image_intensity")
    expect_identical(colnames(m), c("red", "green", "blue"))
    expect_identical(rownames(m), paste0("n", 1:4))
    # the inscribed polygon covers the rasterised disc, up to its rim
    expect_equal(unname(m), f$cols, tolerance = 0.05)
})

test_that("intensity through an affine image matches the plain image", {
    f <- .img_fixture_affine(.rot(0.7, 0.4))
    # the polygons were moved with the image, so "he_affine" under them is
    # the original image under the original polygons
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he_affine", feat_type = "aff")
    ref <- .img_fixture()
    gr <- calculateImageFeatures(ref$g, spat_unit = "nucleus",
        image_name = "he")
    expect_equal(.feats(g, "aff"), .feats(gr, "image_intensity"),
        tolerance = 1e-6)
})

test_that("channels select image layers by name or index", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        channels = c("red", "blue"))
    expect_identical(colnames(.feats(g, "image_intensity")), c("red", "blue"))
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        channels = 2L, method = function(tiles, masks, um_per_px, polys) {
            cbind(nch = rep(dim(tiles)[4], dim(tiles)[1]),
                centre = tiles[, 21, 21, 1])
        }, tile_um = 40)
    m <- .feats(g, "image_custom")
    expect_true(all(m[, "nch"] == 1))
    expect_equal(unname(m[, "centre"]), f$cols[, 2])
    expect_error(calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he", channels = "dapi"), "not in the image")
})

test_that("the morphology provider measures shape without an image", {
    f <- .img_fixture(res = 0.5)
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus",
        method = "morphology")
    m <- .feats(g, "image_morphology")
    expect_identical(colnames(m), c("area", "perimeter", "circularity",
        "elongation"))
    expect_equal(unname(m[, "area"]), rep(pi * 16, 4), tolerance = 0.01)
    expect_equal(unname(m[, "perimeter"]), rep(2 * pi * 4, 4),
        tolerance = 0.01)
    expect_true(all(m[, "circularity"] > 0.98))
    expect_true(all(abs(m[, "elongation"] - 1) < 0.01))
    expect_error(calculateImageFeatures(f$g, spat_unit = "nucleus"),
        "needs an image_name")
})

test_that("a polygon outside the image: white tile, NA intensity", {
    f <- .img_fixture()
    far <- polyStamp(data.table::data.table(circleVertices(8, 30)),
        data.table::data.table(cell_ID = "n5", sdimx = 400, sdimy = 400),
        verbose = FALSE)
    poly <- getPolygonInfo(f$g, name = "nucleus", return_giottoPolygon = TRUE)
    all_p <- createGiottoPolygon(rbind(poly[],
        createGiottoPolygon(far, verbose = FALSE)[]), name = "nucleus",
        verbose = FALSE)
    g <- setGiotto(f$g, all_p, verbose = FALSE)
    g <- calculateImageFeatures(g, spat_unit = "nucleus", image_name = "he",
        method = .centre_provider, tile_um = 40)
    m <- .feats(g, "image_custom")
    expect_equal(unname(m["n5", c("r", "g", "b")]), c(255, 255, 255))
    expect_equal(unname(m[paste0("n", 1:4), c("r", "g", "b")]), f$cols)
    expect_warning(g <- calculateImageFeatures(g, spat_unit = "nucleus",
        image_name = "he"), "1 of 5 polygons")
    m <- .feats(g, "image_intensity")
    expect_true(all(is.na(m["n5", ])))
})

test_that("features are stored with their recipe, centroids and history", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        method = .centre_provider, tile_um = 40, feat_type = "img2",
        name = "centre")
    ex <- getExpression(g, spat_unit = "nucleus", feat_type = "img2",
        values = "centre", output = "exprObj")
    expect_identical(spatUnit(ex), "nucleus")
    expect_identical(colnames(ex[]), paste0("n", 1:4))
    expect_identical(ex@misc$image, "he")
    expect_identical(ex@misc$method, "custom")
    expect_identical(ex@misc$tile_px, 41L)
    expect_equal(ex@misc$um_per_px, c(x = 1, y = 1))
    expect_identical(ex@misc$channels, c("red", "green", "blue"))
    expect_true(any(grepl("_image_features$", names(g@parameters))))
    # centroids were added as spatial locations of the unit
    sl <- getSpatialLocations(g, spat_unit = "nucleus", output = "data.table")
    expect_equal(sort(sl$cell_ID), paste0("n", 1:4))
    expect_equal(sl$sdimx[match(paste0("n", 1:4), sl$cell_ID)],
        f$centres$x, tolerance = 1e-6)
    expect_error(calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he", method = "nope"), "should be one of")
})

test_that("several methods coexist and feed downstream analysis", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he")
    g <- calculateImageFeatures(g, spat_unit = "nucleus",
        method = "morphology")
    expect_identical(dim(.feats(g, "image_intensity")), c(4L, 3L))
    expect_identical(dim(.feats(g, "image_morphology")), c(4L, 4L))
    g <- runPCA(g, spat_unit = "nucleus", feat_type = "image_intensity",
        expression_values = "raw", feats_to_use = NULL, ncp = 2,
        method = "exact", verbose = FALSE)
    pca <- getDimReduction(g, spat_unit = "nucleus",
        feat_type = "image_intensity", reduction_method = "pca",
        output = "matrix")
    expect_identical(dim(pca), c(4L, 2L))
})
