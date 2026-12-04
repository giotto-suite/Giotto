# Tests for the image feature module: imageFeatParam, the analyzeData
# methods on plain data and on a giotto object, and the wrappers
# (calculateImageFeatures() and the specific calculateImageIntensity(),
# calculateMorphology(), calculateImageEmbedding()). The UNI2-h engine needs
# Python and a gated model; its parity with the reference embeddings is
# checked in examples/image_features_comparison/, outside the package tests.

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
    gpoly <- createGiottoPolygon(polys, name = "nucleus", verbose = FALSE)
    img <- createGiottoLargeImage(r, name = "he", use_rast_ext = TRUE,
        verbose = FALSE)
    g <- gwith_options(list(giotto.verbose = FALSE, giotto.use_conda = FALSE,
            giotto.no_python_warn = TRUE), {
        g <- createGiottoObject(expression = matrix(1, 1, 1,
            dimnames = list("x", "dummy")), verbose = FALSE)
        g <- setGiotto(g, gpoly, verbose = FALSE)
        addGiottoLargeImage(g, list(img))
    })
    list(g = g, img = img, polys = gpoly, cols = cols, centres = centres,
        res = res)
}

# The fixture with the image and polygons transformed alike, the image as a
# giottoAffineImage "he_affine".
.img_fixture_affine <- function(lin) {
    f <- .img_fixture()
    aimg <- affine(f$img, lin)
    objName(aimg) <- "he_affine"
    g <- addGiottoLargeImage(f$g, list(aimg))
    f$g <- setGiotto(g, affine(f$polys, lin), verbose = FALSE)
    f$aimg <- aimg
    f
}

.rot <- function(a = 0.3, s = 2) {
    matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2) * s
}

# custom model: the centre pixel's colour, the mask at the centre, the
# mask's size and the tile side
.centre_model <- function(tiles, masks, um_per_px, polys) {
    h <- (dim(tiles)[2] + 1) / 2
    cbind(r = tiles[, h, h, 1], g = tiles[, h, h, 2], b = tiles[, h, h, 3],
        in_mask = masks[, h, h], mask_px = apply(masks, 1, sum),
        side = dim(tiles)[2], um_per_px = um_per_px)
}

.feats <- function(g, feat_type, values = "raw") {
    t(as.matrix(getExpression(g, spat_unit = "nucleus", feat_type = feat_type,
        values = values, output = "matrix")))
}

# params ####

test_that("imageFeatParam builds one class per method with defaults", {
    p <- imageFeatParam("intensity")
    expect_s4_class(p, "intensityImageFeatParam")
    expect_s4_class(p, "analyzeParam")
    expect_identical(p$fun, "mean")
    p <- imageFeatParam("uni2", tile_um = 56)
    expect_s4_class(p, "tileImageFeatParam")
    expect_identical(p$tile_um, 56)
    expect_identical(p$batch_size, 64L)
    expect_s3_class(methodCitation(p), "bibentry")
    expect_s4_class(imageFeatParam("morphology"), "morphologyImageFeatParam")
    expect_s4_class(imageFeatParam("custom", fun = .centre_model),
        "customTileImageFeatParam")
    expect_error(imageFeatParam("custom"), "needs `fun`")
    expect_error(imageFeatParam("intensity", channels = list()), "channels")
    expect_error(imageFeatParam("nope"), "should be one of")
})

test_that("tile models: timm params, the uni2 preset and model names", {
    p <- imageFeatParam("timm", model = "hf-hub:bioptimus/H-optimus-0")
    expect_s4_class(p, "timmTileImageFeatParam")
    expect_identical(p$name, "h_optimus_0")
    expect_identical(p$pooling, "mask")
    expect_identical(p$model_args, list())
    expect_null(p$input_px) # from the model's pretrained configuration
    expect_identical(Giotto:::.image_feat_method(p), "h_optimus_0")
    expect_error(imageFeatParam("timm"), "model")
    expect_error(imageFeatParam("timm", model = "x", pooling = "max"),
        "should be one of")
    expect_error(imageFeatParam("timm", model = "x", name = "a b"))
    u <- imageFeatParam("uni2", pooling = "model", python_env = "py")
    expect_s4_class(u, "timmTileImageFeatParam")
    expect_s4_class(u, "uni2TileImageFeatParam")
    expect_identical(u$model, "hf-hub:MahmoodLab/UNI2-h")
    expect_identical(u$pooling, "model") # preset values can be overridden
    expect_identical(u$input_px, 224L)
    expect_identical(u$name, "uni2")
    expect_identical(imageFeatParam("custom", fun = .centre_model)$name,
        "custom")
})

# an engine defined outside Giotto: a class and one analyzeData() method
setClass("meanTestTileParam", contains = "tileImageFeatParam")
setMethod("analyzeData", signature(x = "array",
    param = "meanTestTileParam"), function(x, param, masks = NULL, ...) {
        n <- dim(x)[1L]
        cbind(mean_in_mask = vapply(seq_len(n), function(k) {
            mean(x[k, , , 1L][masks[k, , ]])
        }, numeric(1L)))
    })

# plain-data methods ####

test_that("analyzeData works on a bare image and polygons", {
    f <- .img_fixture()
    m <- analyzeData(f$img, imageFeatParam("intensity"), polygons = f$polys)
    expect_identical(dim(m), c(4L, 3L))
    expect_identical(rownames(m), paste0("n", 1:4))
    expect_identical(colnames(m), c("red", "green", "blue"))
    expect_identical(attr(m, "recipe")$method, "intensity")
    # a SpatVector works as polygons too
    m2 <- analyzeData(f$img, imageFeatParam("intensity"), polygons = f$polys[])
    expect_equal(m2, m)
    s <- analyzeData(f$polys[], imageFeatParam("morphology"))
    expect_identical(colnames(s), c("area", "perimeter", "circularity",
        "elongation"))
    t <- analyzeData(f$img, imageFeatParam("custom", fun = .centre_model,
        tile_um = 40), polygons = f$polys)
    expect_equal(unname(t[, c("r", "g", "b")]), f$cols)
    expect_identical(attr(t, "recipe")$tile_px, 41L)
})

test_that("a method must return the polygons x features contract", {
    f <- .img_fixture()
    bad <- function(tiles, masks, um_per_px, polys) cbind(a = 1, a = 2)
    expect_error(analyzeData(f$img, imageFeatParam("custom", fun = bad,
        tile_um = 10), polygons = f$polys), "polygons x features")
})

test_that("a tile model from another package plugs in", {
    f <- .img_fixture()
    p <- new("meanTestTileParam", param = list(tile_um = 20,
        batch_size = 2L, block_px = 2048L, name = "meantest"))
    m <- analyzeData(f$img, p, polygons = f$polys)
    expect_identical(rownames(m), paste0("n", 1:4))
    expect_equal(unname(m[, 1]), f$cols[, 1])
    expect_identical(attr(m, "recipe")$method, "meantest")
})

# tiles ####

test_that("tiles are centred on each polygon and its mask", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        method = .centre_model, tile_um = 40, block_px = 64L,
        batch_size = 3L)
    m <- .feats(g, "image_custom")
    expect_identical(rownames(m), paste0("n", 1:4))
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
    expect_true(all(m[, "in_mask"] == 1))
    expect_true(all(abs(m[, "mask_px"] - pi * 64) < 0.15 * pi * 64))
    expect_true(all(m[, "side"] == 41))
    expect_true(all(m[, "um_per_px"] == 1))
})

test_that("tiles use the image's pixel size in microns", {
    f <- .img_fixture(res = 0.5)
    g <- calculateImageEmbedding(f$g, spat_unit = "nucleus",
        image_name = "he", model = .centre_model, tile_um = 20)
    m <- .feats(g, "image_custom")
    expect_true(all(m[, "um_per_px"] == 0.5))
    expect_true(all(m[, "side"] == 41))
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
})

test_that("an affine image is read through its transform", {
    f <- .img_fixture_affine(.rot())
    g <- calculateImageEmbedding(f$g, spat_unit = "nucleus",
        image_name = "he_affine", model = .centre_model, tile_um = 80)
    m <- .feats(g, "image_custom")
    expect_equal(unname(m[, c("r", "g", "b")]), f$cols)
    expect_true(all(m[, "in_mask"] == 1))
    expect_equal(unname(m[, "um_per_px"]), rep(2, 4), tolerance = 1e-9)
    expect_true(all(m[, "side"] == 41))
})

test_that("tiles need square pixels; intensity does not", {
    f <- .img_fixture_affine(diag(c(2, 1)))
    expect_error(calculateImageEmbedding(f$g, spat_unit = "nucleus",
        image_name = "he_affine", model = .centre_model), "square pixels")
    expect_no_error(calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he_affine"))
})

# intensity ####

test_that("intensity is the mean of each channel within each polygon", {
    f <- .img_fixture()
    g <- calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he")
    m <- .feats(g, "image_intensity")
    expect_identical(colnames(m), c("red", "green", "blue"))
    expect_identical(rownames(m), paste0("n", 1:4))
    # the inscribed polygon covers the rasterised disc, up to its rim
    expect_equal(unname(m), f$cols, tolerance = 0.05)
    # the umbrella with the default method gives the same
    g2 <- calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he")
    expect_equal(.feats(g2, "image_intensity"), m)
})

test_that("intensity through an affine image matches the plain image", {
    f <- .img_fixture_affine(.rot(0.7, 0.4))
    # the polygons were moved with the image, so "he_affine" under them is
    # the original image under the original polygons
    g <- calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he_affine", feat_type = "aff")
    ref <- calculateImageIntensity(.img_fixture()$g, spat_unit = "nucleus",
        image_name = "he")
    expect_equal(.feats(g, "aff"), .feats(ref, "image_intensity"),
        tolerance = 1e-6)
})

test_that("channels select image layers by name or index", {
    f <- .img_fixture()
    g <- calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he", channels = c("red", "blue"))
    expect_identical(colnames(.feats(g, "image_intensity")), c("red", "blue"))
    g <- calculateImageEmbedding(f$g, spat_unit = "nucleus",
        image_name = "he", channels = 2L, tile_um = 40,
        model = function(tiles, masks, um_per_px, polys) {
            cbind(nch = rep(dim(tiles)[4], dim(tiles)[1]),
                centre = tiles[, 21, 21, 1])
        })
    m <- .feats(g, "image_custom")
    expect_true(all(m[, "nch"] == 1))
    expect_equal(unname(m[, "centre"]), f$cols[, 2])
    expect_error(calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he", channels = "dapi"), "not in the image")
})

# morphology ####

test_that("morphology measures shape without an image", {
    f <- .img_fixture(res = 0.5)
    g <- calculateMorphology(f$g, spat_unit = "nucleus")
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

# edges, storage, downstream ####

test_that("a polygon outside the image: white tile, NA intensity", {
    f <- .img_fixture()
    far <- polyStamp(data.table::data.table(circleVertices(8, 30)),
        data.table::data.table(cell_ID = "n5", sdimx = 400, sdimy = 400),
        verbose = FALSE)
    all_p <- createGiottoPolygon(rbind(f$polys[],
        createGiottoPolygon(far, verbose = FALSE)[]), name = "nucleus",
        verbose = FALSE)
    g <- setGiotto(f$g, all_p, verbose = FALSE)
    g <- calculateImageEmbedding(g, spat_unit = "nucleus", image_name = "he",
        model = .centre_model, tile_um = 40)
    m <- .feats(g, "image_custom")
    expect_equal(unname(m["n5", c("r", "g", "b")]), c(255, 255, 255))
    expect_equal(unname(m[paste0("n", 1:4), c("r", "g", "b")]), f$cols)
    expect_warning(g <- calculateImageIntensity(g, spat_unit = "nucleus",
        image_name = "he"), "1 of 5 polygons")
    m <- .feats(g, "image_intensity")
    expect_true(all(is.na(m["n5", ])))
})

test_that("features are stored with their recipe, centroids and history", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        method = .centre_model, tile_um = 40, feat_type = "img2",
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
    hist <- g@parameters
    step <- hist[[grep("_image_features$", names(hist))[1]]]
    expect_s4_class(attr(step, "attachments")$param,
        "customTileImageFeatParam")
    # centroids were added as spatial locations of the unit
    sl <- getSpatialLocations(g, spat_unit = "nucleus", output = "data.table")
    expect_equal(sl$sdimx[match(paste0("n", 1:4), sl$cell_ID)],
        f$centres$x, tolerance = 1e-6)
    # or the matrix alone
    m <- calculateImageFeatures(f$g, spat_unit = "nucleus", image_name = "he",
        return_gobject = FALSE)
    expect_true(is.matrix(m))
    expect_identical(rownames(m), paste0("n", 1:4))
    expect_error(calculateImageFeatures(f$g, spat_unit = "nucleus",
        param = list()), "imageFeatParam")
})

test_that("several methods coexist and feed downstream analysis", {
    f <- .img_fixture()
    g <- calculateImageIntensity(f$g, spat_unit = "nucleus",
        image_name = "he")
    g <- calculateMorphology(g, spat_unit = "nucleus")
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

# timm worker ####

test_that("the timm worker cuts the same tiles and masks as imageTileApply", {
    skip_on_cran()
    skip_if_not_installed("callr")
    skip_if_not_installed("reticulate", "1.41")
    # a stand-in for the timm module (numpy only): per tile, the red value at
    # the centre, the mask's pixel count and the mean red inside the mask
    dir <- tempfile("timm_stub")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    # the real module's HDF5 writer, around the stub's embed()
    real <- readLines(system.file("python", "image_features_timm.py",
        package = "Giotto"))
    h5_src <- real[seq(grep("^_H5 = \\{\\}", real), length(real))]
    writeLines(c(
        "import numpy as np",
        "def load(model, kwargs=None, device=None, threads=None,",
        "         checkpoint=None, strict=True, revision=None):",
        "    return 'stub'",
        "def weights_info(key):",
        "    return {'model': 'stub', 'hub_commit': 'abc', 'n_params': 3}",
        "def embed(key, tiles, masks=None, input_px=None, mean=None,",
        "          std=None, pooling='mask', batch_size=32):",
        "    t = np.asarray(tiles, dtype=np.float64)",
        "    m = np.asarray(masks, dtype=bool)",
        "    h = t.shape[1] // 2",
        "    inmask = (t[..., 0] * m).sum(axis=(1, 2)) / m.sum(axis=(1, 2))",
        "    return np.stack([t[:, h, h, 0], m.sum(axis=(1, 2)), inmask], 1)",
        h5_src
    ), file.path(dir, "image_features_timm.py"))
    f <- .img_fixture()
    p <- imageFeatParam("timm", model = "stub", tile_um = 40,
        block_px = 64L, batch_size = 3L)
    plan <- imageTilePlan(f$img, polygons = f$polys, tile_um = 40, rgb = TRUE)
    args <- c(list(raster = tilework::rasterSpec(plan$raster),
        plan = plan$plan,
        polygons = terra::wrap(plan$polygons), lyr = plan$lyr,
        fill = plan$fill, value_range = plan$value_range, batch_size = 3L,
        block = 64L, module_dir = dir),
        list(model = "stub", model_args = list(), device = NULL,
            threads = NULL, input_px = NULL, mean = NULL, std = NULL,
            pooling = "mask"))
    got <- tryCatch(GiottoUtils::py_run(Giotto:::.image_feat_timm_worker,
        args = args, requirements = "numpy"), error = function(e) {
            skip(paste("no Python worker:", conditionMessage(e)))
        })
    ref <- analyzeData(f$img, imageFeatParam("custom", tile_um = 40,
        fun = function(tiles, masks, um_per_px, polys) {
            h <- (dim(tiles)[2] + 1) / 2
            cbind(tiles[, h, h, 1], apply(masks, 1, sum),
                vapply(seq_len(dim(tiles)[1]), function(k) {
                    mean(tiles[k, , , 1][masks[k, , ]])
                }, numeric(1)))
        }), polygons = f$polys)
    expect_equal(unname(got[, 1:3]), unname(ref[, 1:3]), ignore_attr = TRUE)
    expect_true(all(got[, 2] > 0))
    expect_equal(attr(got, "weights")$hub_commit, "abc")

    # h5_file: the embeddings go from Python to the file, rows in polygon
    # order, and read back as features x polygons
    skip_if_not_installed("HDF5Array")
    h5 <- file.path(dir, "emb.h5")
    ids <- f$polys[]$poly_ID
    got5 <- tryCatch(GiottoUtils::py_run(Giotto:::.image_feat_timm_worker,
        args = c(args, list(h5_file = h5, ids = ids)),
        requirements = c("numpy", "h5py")), error = function(e) {
            skip(paste("no h5py worker:", conditionMessage(e)))
        })
    expect_equal(got5$h5_file, h5)
    expect_equal(attr(got5, "weights")$n_params, 3L)
    a <- HDF5Array::HDF5Array(h5, "embedding")
    expect_equal(dim(a), c(3L, length(ids)))
    expect_equal(t(as.matrix(a)), unname(got[, 1:3]), tolerance = 1e-6,
        ignore_attr = TRUE)
    expect_equal(as.vector(HDF5Array::HDF5Array(h5, "cell_ids")), ids)
})

test_that("an HDF5-backed embedding is stored and used downstream", {
    skip_if_not_installed("HDF5Array")
    set.seed(3)
    n <- 60L
    ids <- sprintf("cell_%02d", seq_len(n))
    m <- matrix(rnorm(n * 8L), n, 8L)
    h5 <- tempfile(fileext = ".h5")
    # as h5py writes it: (polygons, features) row-major = features x polygons
    HDF5Array::writeHDF5Array(t(m), h5, "embedding")
    d <- t(HDF5Array::HDF5Array(h5, "embedding"))
    dimnames(d) <- list(ids, paste0("f", 1:8))
    rec <- list(method = "stub")
    res <- Giotto:::.image_feat_check_contract(d, ids, recipe = rec)
    expect_s4_class(res, "DelayedMatrix")
    ex <- createExprObj(t(res), name = "raw", spat_unit = "cell",
        feat_type = "image_stub", provenance = "cell")
    expect_s4_class(ex[], "DelayedMatrix")
    g <- createGiottoObject(expression = list(cell = list(image_stub =
        list(raw = ex[]))), verbose = FALSE)
    g <- runPCA(g, feat_type = "image_stub", expression_values = "raw",
        feats_to_use = NULL, ncp = 3L, scale_unit = FALSE, verbose = FALSE)
    pca <- getDimReduction(g, feat_type = "image_stub", output = "matrix")
    ref <- prcomp(m, center = TRUE, scale. = FALSE)$x[, 1:3]
    expect_equal(abs(unname(pca)), abs(unname(ref)), tolerance = 1e-6)
    # with GiottoDisk, auto PCA reads the on-disk matrix with gram-eigen
    skip_if_not_installed("GiottoDisk")
    a <- t(res)
    expect_s4_class(reduceData(a, pcaParam("auto", dry_run = TRUE)),
        "gramEigenPcaParam")
    expect_s4_class(reduceData(as.matrix(a), pcaParam("auto",
        dry_run = TRUE)), "irlbaPcaParam")
})

test_that("timm params take weights and an HDF5 output", {
    ck <- tempfile(fileext = ".safetensors")
    writeLines("x", ck)
    p <- imageFeatParam("timm", model = "resnet18", checkpoint = ck,
        revision = "main", h5_file = file.path(tempdir(), "e.h5"))
    expect_equal(p$checkpoint, normalizePath(ck))
    expect_true(p$checkpoint_strict)
    expect_equal(p$revision, "main")
    expect_match(p$h5_file, "e\\.h5$")
    expect_error(imageFeatParam("timm", model = "x",
        checkpoint = tempfile()), "does not exist")
    expect_error(imageFeatParam("timm", model = "x",
        h5_file = tempfile(fileext = ".csv")))
    expect_error(imageFeatParam("timm", model = "x",
        h5_file = "/no/such/dir/e.h5"))
})

test_that("any tile engine writes its features to h5_file", {
    skip_if_not_installed("HDF5Array")
    skip_if_not_installed("rhdf5")
    f <- .img_fixture()
    fun <- function(tiles, masks, um_per_px, polys) {
        cbind(red = tiles[, 3, 3, 1], area = apply(masks, 1, sum))
    }
    ref <- analyzeData(f$img, imageFeatParam("custom", tile_um = 40,
        fun = fun), polygons = f$polys)
    h5 <- tempfile(fileext = ".h5")
    got <- analyzeData(f$img, imageFeatParam("custom", tile_um = 40,
        fun = fun, h5_file = h5, batch_size = 2L), polygons = f$polys)
    expect_s4_class(got, "DelayedMatrix")
    expect_equal(as.matrix(got), unclass(ref), ignore_attr = TRUE)
    expect_equal(dimnames(got), dimnames(ref))
    expect_equal(as.vector(HDF5Array::HDF5Array(h5, "cell_ids")),
        f$polys[]$poly_ID)
    expect_error(analyzeData(f$img, imageFeatParam("custom", tile_um = 40,
        fun = fun, h5_file = h5), polygons = f$polys), "exists")
})

test_that("morphology elongation matches the per-polygon covariance", {
    f <- .img_fixture()
    sv <- f$polys[]
    sv <- rbind(sv, terra::vect("POLYGON ((0 0, 10 0, 10 2, 0 2, 0 0))"))
    sv$poly_ID[nrow(sv)] <- "rect"
    m <- analyzeData(sv, imageFeatParam("morphology"))
    ref <- vapply(seq_len(nrow(sv)), function(i) {
        xy <- unique(terra::geom(sv[i])[, c("x", "y")])
        ev <- eigen(stats::cov(xy), symmetric = TRUE)$values
        sqrt(ev[1] / ev[2])
    }, numeric(1))
    expect_equal(unname(m[, "elongation"]), ref)
    expect_gt(m["rect", "elongation"], 4)
})

test_that("an HDF5-backed timm result keeps its weights in the recipe", {
    skip_if_not_installed("HDF5Array")
    f <- .img_fixture()
    h5 <- tempfile(fileext = ".h5")
    w <- list(hub_commit = "abc123", n_params = 10L)
    # stand-in for the Python worker in h5 mode: the attributes sit on a
    # DelayedMatrix that analyzeData() then renames
    local_mocked_bindings(.image_feat_timm_image = function(plan, param,
            ids, verbose) {
        HDF5Array::writeHDF5Array(matrix(as.numeric(seq_len(8L)), 2L,
            length(ids)), h5, "embedding")
        out <- t(HDF5Array::HDF5Array(h5, "embedding"))
        colnames(out) <- c("f1", "f2")
        attr(out, "weights") <- w
        attr(out, "py_versions") <- c(python = "3.12")
        out
    })
    p <- imageFeatParam("timm", model = "resnet18", tile_um = 20,
        h5_file = h5)
    m <- analyzeData(f$img, p, polygons = f$polys)
    expect_s4_class(m, "DelayedMatrix")
    expect_identical(attr(m, "recipe")$weights, w)
    expect_identical(attr(m, "recipe")$py_versions, c(python = "3.12"))
})

test_that("the timm worker gets the image's value range and the batch size", {
    f <- .img_fixture()
    got <- NULL
    local_mocked_bindings(.image_feat_timm_py = function(param, data,
            verbose = NULL) {
        got <<- data
        n <- if (is.null(data$tiles)) length(data$plan) else
            dim(data$tiles)[1L]
        matrix(0, n, 2L, dimnames = list(NULL, c("f1", "f2")))
    })
    p <- imageFeatParam("timm", model = "resnet18", tile_um = 20,
        batch_size = 7L)
    analyzeData(f$img, p, polygons = f$polys)
    expect_equal(got$value_range, imageValueRange(f$img))
    expect_identical(got$batch_size, 7L)
    # given tiles: the batch size reaches the worker too
    analyzeData(array(0L, c(2L, 5L, 5L, 3L)), p)
    expect_identical(got$batch_size, 7L)
})

test_that("an existing h5_file is not replaced without overwrite = TRUE", {
    f <- .img_fixture()
    h5 <- tempfile(fileext = ".h5")
    writeLines("keep", h5)
    p <- imageFeatParam("timm", model = "resnet18", tile_um = 20,
        h5_file = h5)
    expect_error(analyzeData(f$img, p, polygons = f$polys), "exists")
    expect_identical(readLines(h5), "keep")
    expect_true(imageFeatParam("timm", model = "resnet18", h5_file = h5,
        overwrite = TRUE)$overwrite)
})

test_that("in-memory image features are stored as a dense matrix", {
    f <- .img_fixture()
    g <- calculateImageFeatures(f$g, spat_unit = "nucleus",
        image_name = "he", method = "morphology", verbose = FALSE)
    m <- getExpression(g, spat_unit = "nucleus",
        feat_type = "image_morphology", output = "matrix")
    expect_s4_class(m, "dgeMatrix")
})
