# Image processing: imageProcessParam() ops streamed through
# tilework::rasterApply() by processData(<giottoLargeImage>) and
# processImages().

skip_if_not_installed("tilework")

.mif_img <- function(H = 40L, W = 50L, seed = 1L) {
    set.seed(seed)
    r <- terra::rast(nrows = H, ncols = W, nlyrs = 4L,
        extent = c(0, W, -H, 0),
        vals = round(runif(H * W * 4L) * 4000))
    names(r) <- c("DAPI", "CD3", "AF1", "AF2")
    f <- tempfile(fileext = ".tif")
    terra::writeRaster(r, f, datatype = "INT2U")
    createGiottoLargeImage(f, name = "mif", use_rast_ext = TRUE,
        verbose = FALSE)
}

.he_img <- function(H = 30L, W = 40L, seed = 2L) {
    set.seed(seed)
    v <- cbind(
        r = round(runif(H * W, 120, 250)),
        g = round(runif(H * W, 60, 250)),
        b = round(runif(H * W, 120, 250))
    )
    r <- terra::rast(nrows = H, ncols = W, nlyrs = 3L,
        extent = c(0, W, -H, 0))
    terra::values(r) <- v
    names(r) <- c("r", "g", "b")
    createGiottoLargeImage(r, name = "he", use_rast_ext = TRUE,
        verbose = FALSE)
}

.vals <- function(img) terra::values(img@raster_object)

test_that("params validate", {
    expect_s4_class(imageProcessParam("gaussian", sigma = 1),
        "gaussianImageProcessParam")
    expect_error(imageProcessParam("gaussian", sigma = 0))
    expect_error(imageProcessParam("percentile_stretch", lower = 50,
        upper = 10), "lower < upper")
    expect_error(imageProcessParam("af_subtract", af = "AF1"))
    expect_error(imageProcessParam("af_subtract", af = c(CD3 = "AF1"),
        ratio = c(CD8 = 1, CD3 = 2)))
    expect_error(imageProcessParam("reinhard"), "needs a `target`")
    expect_error(imageProcessParam("custom", fun = function(x) x))
    expect_s4_class(asPixelOp(imageProcessParam("median", radius = 2L)),
        "pixelOp")
    expect_error(asPixelOp(normParam("log")), "No pixel operation")
})

test_that("af_subtract subtracts, clips at 0 and can drop the AF layers", {
    img <- .mif_img()
    v <- .vals(img)
    p <- imageProcessParam("af_subtract", af = c(CD3 = "AF1", DAPI = "AF2"),
        ratio = c(CD3 = 0.5, DAPI = 1))
    out <- processData(img, p, name = "corr")
    o <- .vals(out)
    # an integer image stays integer: values truncate, as in mifr
    expect_equal(unname(o[, "CD3"]),
        trunc(pmax(v[, "CD3"] - 0.5 * v[, "AF1"], 0)))
    expect_equal(unname(o[, "DAPI"]), pmax(v[, "DAPI"] - v[, "AF2"], 0))
    expect_equal(unname(o[, "AF1"]), unname(v[, "AF1"]))
    expect_equal(objName(out), "corr")
    # integer input stays integer
    expect_match(terra::datatype(out@raster_object)[[1L]], "^INT")

    out2 <- processData(img, imageProcessParam("af_subtract",
        af = c(CD3 = "AF1"), drop_af = TRUE))
    expect_equal(names(out2), c("DAPI", "CD3", "AF2"))

    # exposure ratios from the channel table
    imageMetadata(img) <- list(channels = data.frame(
        name = names(img), ExposureTime = c(10, 200, 100, 50)))
    out3 <- processData(img, imageProcessParam("af_subtract",
        af = c(CD3 = "AF1"), ratio = "exposure"))
    expect_equal(unname(.vals(out3)[, "CD3"]),
        pmax(v[, "CD3"] - 2 * v[, "AF1"], 0))
})

test_that("af_subtract keeps integer blocks integer for whole ratios", {
    op <- asPixelOp(imageProcessParam("af_subtract",
        af = c(CD3 = "AF1"), ratio = 2))
    v <- cbind(CD3 = c(10L, 3L, 65535L), AF1 = c(2L, 5L, 0L))
    ctx <- list(params = op$params, names = colnames(v))
    o <- op$kernel(v, ctx)
    expect_type(o, "integer")
    expect_identical(o[, "CD3"], c(6L, 0L, 65535L))
    op2 <- asPixelOp(imageProcessParam("af_subtract",
        af = c(CD3 = "AF1"), ratio = 0.5))
    o2 <- op2$kernel(v, list(params = op2$params, names = colnames(v)))
    expect_type(o2, "double")
    expect_identical(o2[, "CD3"], c(9, 0.5, 65535))
})

test_that("a leading select reads only its layers and stays in the history", {
    img <- .mif_img()
    out <- processData(img, list(imageProcessParam("select",
        channels = c("CD3", "AF1")), imageProcessParam("gamma", gamma = 1,
        max = 4000)), datatype = "FLT4S")
    expect_equal(names(out), c("CD3", "AF1"))
    expect_equal(unname(.vals(out)), unname(.vals(img)[, c("CD3", "AF1")]),
        tolerance = 1e-5)
    expect_equal(imageMetadata(out)$history[[1L]]$op, c("select", "gamma"))
    expect_error(processData(img, list(imageProcessParam("select",
        channels = "nope"), imageProcessParam("gamma", gamma = 1))),
        "not found")
})

test_that("select keeps, orders and renames layers", {
    img <- .mif_img()
    out <- processData(img, imageProcessParam("select",
        channels = c("CD3", "DAPI"), names = c("cd3", "nuclei")))
    expect_equal(names(out), c("cd3", "nuclei"))
    expect_equal(unname(.vals(out)[, "cd3"]), unname(.vals(img)[, "CD3"]))
})

test_that("percentile_stretch uses exact global percentiles", {
    img <- .mif_img()
    v <- .vals(img)
    out <- processData(img, imageProcessParam("percentile_stretch",
        lower = 2, upper = 98, max = 4000, out_max = 1000,
        channels = "CD3"), datatype = "FLT4S")
    lo <- unname(stats::quantile(v[, "CD3"], 0.02, type = 1))
    hi <- unname(stats::quantile(v[, "CD3"], 0.98, type = 1))
    ref <- pmin(pmax((v[, "CD3"] - lo) / (hi - lo), 0), 1) * 1000
    expect_equal(unname(.vals(out)[, "CD3"]), ref, tolerance = 1e-5)
    expect_equal(unname(.vals(out)[, "DAPI"]), unname(v[, "DAPI"]))
})

test_that("percentile_stretch works on float images and wide integer types", {
    img <- .mif_img()
    v <- .vals(img)[, "CD3"]
    # float 0..1: the range is 0..1, not 0..65535 rounded into integer bins
    fl <- createGiottoLargeImage(img@raster_object[["CD3"]] / 4000,
        use_rast_ext = TRUE, verbose = FALSE)
    expect_equal(imageValueRange(fl), c(0, 1), ignore_attr = TRUE)
    out <- processData(fl, imageProcessParam("percentile_stretch",
        lower = 2, upper = 98), datatype = "FLT4S")
    lo <- unname(stats::quantile(v / 4000, 0.02, type = 1))
    hi <- unname(stats::quantile(v / 4000, 0.98, type = 1))
    ref <- pmin(pmax((v / 4000 - lo) / (hi - lo), 0), 1)
    # 65536 bins over 0..1: within a bin width of the exact percentiles
    expect_equal(unname(.vals(out)[, 1]), ref, tolerance = 1e-3)
    expect_equal(range(.vals(out)), c(0, 1))

    # a uint32 range gets 65536 bins, not 2^32
    b <- .hist_bins(c(0, 2^32 - 1), is_int = TRUE)
    expect_identical(b$n, 65536L)
    expect_false(b$int)
    expect_identical(.hist_bins(c(0, 255), is_int = TRUE)$n, 256L)
})

test_that("clahe and reinhard follow the value range", {
    he <- .he_img()
    v8 <- .vals(he)
    f16 <- tempfile(fileext = ".tif")
    terra::writeRaster(he@raster_object * 257, f16, datatype = "INT2U")
    he16 <- createGiottoLargeImage(f16, use_rast_ext = TRUE, verbose = FALSE)
    tgt <- list(mean = c(60, 20, -10), sd = c(10, 5, 4))
    r8 <- processData(he, imageProcessParam("reinhard", target = tgt),
        datatype = "FLT4S")
    r16 <- processData(he16, imageProcessParam("reinhard", target = tgt),
        datatype = "FLT4S")
    expect_equal(unname(.vals(r16)) / 257, unname(.vals(r8)),
        tolerance = 1e-4)

    c8 <- processData(he, imageProcessParam("clahe", tiles = 2),
        datatype = "FLT4S")
    fl <- createGiottoLargeImage(he@raster_object / 255,
        use_rast_ext = TRUE, verbose = FALSE)
    imageMetadata(fl) <- list(value_range = c(0, 1))
    cf <- processData(fl, imageProcessParam("clahe", tiles = 2,
        nbins = 256), datatype = "FLT4S")
    expect_lte(max(.vals(cf)), 1)
    expect_gt(stats::cor(as.vector(.vals(cf)), as.vector(.vals(c8))), 0.99)
})

test_that("gamma follows its formula", {
    img <- .mif_img()
    v <- .vals(img)
    out <- processData(img, imageProcessParam("gamma", gamma = 0.5,
        max = 4000), datatype = "FLT4S")
    expect_equal(unname(.vals(out)), unname(4000 * (v / 4000)^0.5),
        tolerance = 1e-5)
})

test_that("neighbourhood ops do not depend on the tiling", {
    img <- .mif_img()
    params <- list(
        imageProcessParam("gaussian", sigma = 1.5),
        imageProcessParam("median", radius = 2L),
        imageProcessParam("tophat", radius = 3L),
        imageProcessParam("clahe", tiles = c(2, 3), max = 4000)
    )
    for (p in params) {
        a <- processData(img, p, datatype = "FLT4S")
        b <- processData(img, p, datatype = "FLT4S", memory_gb = 1e-6)
        t <- processData(img, p, datatype = "FLT4S", route = "tiles",
            tile_size = 13L, parallel_params = list(method = "sequential"))
        expect_equal(.vals(b), .vals(a), tolerance = 1e-6)
        expect_equal(.vals(t), .vals(a), tolerance = 1e-6)
    }
})

test_that("gaussian and median match terra's focal away from the border", {
    img <- .mif_img()
    r <- img@raster_object[["CD3"]]
    g <- processData(img, imageProcessParam("median", radius = 1L,
        channels = "CD3"), datatype = "FLT4S")
    ref <- terra::focal(r, w = 3, fun = "median")
    a <- terra::as.matrix(g@raster_object[["CD3"]], wide = TRUE)
    b <- terra::as.matrix(ref, wide = TRUE)
    inner <- 2:(nrow(a) - 1L)
    innerc <- 2:(ncol(a) - 1L)
    expect_equal(a[inner, innerc], b[inner, innerc])
})

test_that("tophat removes the opening (brute force away from the border)", {
    img <- .mif_img(H = 25L, W = 30L)
    out <- processData(img, imageProcessParam("tophat", radius = 2L,
        channels = "DAPI"), datatype = "FLT4S")
    m <- terra::as.matrix(img@raster_object[["DAPI"]], wide = TRUE)
    mf <- function(m, r, f) {
        o <- m
        for (i in seq_len(nrow(m))) for (j in seq_len(ncol(m))) {
            ii <- max(1, i - r):min(nrow(m), i + r)
            jj <- max(1, j - r):min(ncol(m), j + r)
            o[i, j] <- f(m[ii, jj])
        }
        o
    }
    opening <- mf(mf(m, 2, min), 2, max)
    a <- terra::as.matrix(out@raster_object[["DAPI"]], wide = TRUE)
    inner <- 5:(nrow(m) - 4L)
    innerc <- 5:(ncol(m) - 4L)
    expect_equal(a[inner, innerc], (m - opening)[inner, innerc])
})

test_that("reinhard matches the target's Lab statistics", {
    img <- .he_img()
    tgt <- list(mean = c(60, 20, -10), sd = c(10, 5, 4))
    out <- processData(img, imageProcessParam("reinhard", target = tgt,
        tissue_max = 256), datatype = "FLT4S")
    lab <- .rgb_to_lab(.vals(out))
    expect_equal(unname(colMeans(lab)), tgt$mean, tolerance = 0.02)
    expect_equal(unname(apply(lab, 2, sd)), tgt$sd, tolerance = 0.05)
    # to itself: no change
    self <- processData(img, imageProcessParam("reinhard", target = img,
        tissue_max = 256), datatype = "FLT4S")
    expect_equal(.vals(self), .vals(img), tolerance = 0.02)
    # glass is left alone
    gl <- processData(img, imageProcessParam("reinhard", target = tgt,
        tissue_max = 0), datatype = "FLT4S")
    expect_equal(.vals(gl), .vals(img))
})

test_that("Lab conversion round-trips", {
    v <- cbind(c(0, 255, 120, 30), c(0, 255, 60, 200), c(0, 255, 200, 90))
    expect_equal(.lab_to_rgb(.rgb_to_lab(v)), v, tolerance = 1e-6,
        ignore_attr = TRUE)
    expect_equal(unname(.rgb_to_lab(rbind(c(255, 255, 255)))),
        rbind(c(100, 0, 0)), tolerance = 1e-3)
})

test_that("deconvolve separates hematoxylin from eosin", {
    m <- .stain_matrix("HED")
    od <- rbind(2 * m["hematoxylin", ], 1.5 * m["eosin", ])
    rgb <- 255 * 10^(-od)
    r <- terra::rast(nrows = 1, ncols = 2, nlyrs = 3, extent = c(0, 2, 0, 1))
    terra::values(r) <- rgb
    img <- createGiottoLargeImage(r, use_rast_ext = TRUE, verbose = FALSE)
    imageMetadata(img) <- list(value_range = c(0, 255))
    out <- processData(img, imageProcessParam("deconvolve", stains = "HED"))
    o <- .vals(out)
    expect_equal(colnames(o), c("hematoxylin", "eosin", "dab"))
    expect_equal(unname(o[1, ]), c(2, 0, 0), tolerance = 0.02)
    expect_equal(unname(o[2, ]), c(0, 1.5, 0), tolerance = 0.02)
})

test_that("an 8-bit file defaults to max 255: glass deconvolves to ~0", {
    f <- tempfile(fileext = ".tif")
    r <- terra::rast(nrows = 1, ncols = 2, nlyrs = 3, extent = c(0, 2, 0, 1))
    # 254: terra writes 255 as the INT1U NoData flag
    terra::values(r) <- rbind(c(254, 254, 254), c(120, 60, 200))
    terra::writeRaster(r, f, datatype = "INT1U")
    img <- createGiottoLargeImage(f, use_rast_ext = TRUE, verbose = FALSE)
    expect_identical(.image_value_max(imageProcessParam("deconvolve",
        stains = "HE"), img), 255)
    o <- .vals(processData(img, imageProcessParam("deconvolve",
        stains = "HE")))
    expect_true(all(abs(o[1, ]) < 0.01))
    expect_gt(o[2, "hematoxylin"], 0)
})

test_that("custom kernels, with stats, run on chosen channels", {
    img <- .mif_img()
    v <- .vals(img)
    p <- imageProcessParam("custom", name = "centre", channels = "CD3",
        fun = function(v, ctx) sweep(v, 2L, ctx$stats),
        stats = list(map = function(v, ctx) cbind(colSums(v), nrow(v)),
            reduce = function(parts) {
                s <- Reduce(`+`, parts)
                s[, 1L] / s[, 2L]
            }))
    out <- processData(img, p, datatype = "FLT4S")
    expect_equal(unname(.vals(out)[, "CD3"]),
        unname(v[, "CD3"] - mean(v[, "CD3"])), tolerance = 1e-5)
    expect_equal(unname(attr(out, "stats")$`centre[CD3]`),
        mean(v[, "CD3"]))
})

test_that("existing pixel params stream with the same pixels", {
    img <- .mif_img()
    r <- img@raster_object
    for (p in list(normParam("arcsinh", c = 150),
        thresholdParam("binarize", threshold = 2000),
        thresholdParam("minmax", lower = 500, upper = 3000))) {
        out <- processData(img, p, datatype = "FLT4S")
        ref <- processData(r, p)
        expect_equal(unname(.vals(out)), unname(terra::values(ref)),
            tolerance = 1e-6)
    }
})

test_that("frame, metadata and history carry through", {
    img <- .mif_img()
    imageMetadata(img) <- list(um_per_px = 0.5)
    out <- processData(img, list(
        imageProcessParam("af_subtract", af = c(CD3 = "AF1"),
            drop_af = TRUE),
        imageProcessParam("gaussian", sigma = 1)
    ), name = "smooth")
    expect_equal(as.vector(ext(out)), as.vector(ext(img)))
    md <- imageMetadata(out)
    expect_equal(md$um_per_px, c(0.5, 0.5))
    expect_equal(md$channels$name, c("DAPI", "CD3", "AF2"))
    expect_length(md$history, 1L)
    expect_equal(md$history[[1L]]$op, c("af_subtract", "gaussian"))
    expect_true(file.exists(out@file_path))
    # processing the result again appends to its history
    out2 <- processData(out, imageProcessParam("median"))
    expect_length(imageMetadata(out2)$history, 2L)

    # an affine image keeps its transform
    aimg <- spin(img, 30)
    expect_s4_class(aimg, "giottoAffineImage")
    aout <- processData(aimg, imageProcessParam("median"))
    expect_s4_class(aout, "giottoAffineImage")
    expect_equal(aout@affine, aimg@affine)
})

test_that("processImages stores the new image and records the param", {
    img <- .mif_img()
    g <- giotto()
    g <- setGiotto(g, img, verbose = FALSE)
    p <- imageProcessParam("tophat", radius = 3L)
    g <- processImages(g, "mif", param = p, name = "mif_bg", verbose = FALSE)
    expect_true("mif_bg" %in% list_images_names(g, img_type = "largeImage"))
    last <- g@parameters[[length(g@parameters)]]
    expect_s4_class(attr(last, "attachments")$param[[1L]],
        "tophatImageProcessParam")
    expect_error(processImages(g, "mif", param = normParam("log")),
        "pixel op")
})

test_that("ops without a value state method are unknown and float", {
    setClass("myRangeParam", contains = "imageProcessParam",
        where = globalenv())
    on.exit(removeClass("myRangeParam", where = globalenv()), add = TRUE)
    p <- new("myRangeParam", param = list())
    st <- pixelOpState(p, .image_state(.mif_img()))
    expect_false(st$integer)
    expect_false(st$known)
    expect_equal(st$range, c(0, 65535))
    expect_false(.has_pixel_op(list(p)))
    expect_true(.has_pixel_op(list(imageProcessParam("gamma", gamma = 2))))
    for (m in c("reinhard", "deconvolve", "clahe")) {
        expect_s3_class(methodCitation(imageProcessParam(m,
            target = list(mean = c(1, 1, 1), sd = c(1, 1, 1)))), "bibentry")
    }
})

# The ops of a chain are set up for what the ops before them produce, not
# for the input image.
test_that("an op after another takes the range the first produces", {
    img <- .mif_img()
    st <- list(imageProcessParam("percentile_stretch", lower = 2,
        upper = 98, out_max = 1))
    s1 <- .vals(processData(img, st))
    # gamma on 0..1, not on 0..65535
    out <- processData(img, c(st, imageProcessParam("gamma", gamma = 0.5)))
    expect_equal(unname(.vals(out)), unname(sqrt(s1)), tolerance = 1e-5)
    expect_lte(max(.vals(out)), 1)

    # clahe after arcsinh: bins over the arcsinh range (was one constant)
    cl <- imageProcessParam("clahe", tiles = 2)
    out <- processData(img, list(normParam("arcsinh"), cl))
    expect_gt(min(apply(.vals(out), 2L, stats::sd)), 0)
    # the same as clahe on the arcsinh image with that range set
    a <- processData(img, normParam("arcsinh"))
    imageMetadata(a) <- list(value_range = asinh(c(0, 65535) / 5))
    expect_equal(unname(.vals(out)), unname(.vals(processData(a, cl))),
        tolerance = 1e-5)
    expect_identical(terra::datatype(out@raster_object)[[1L]], "FLT4S")
})

test_that("percentile_stretch after deconvolve stretches optical density", {
    he <- .he_img()
    out <- processData(he, list(imageProcessParam("deconvolve",
        stains = "HE"), imageProcessParam("percentile_stretch", lower = 1,
        upper = 99, out_max = 1)))
    v <- .vals(out)
    expect_equal(range(v), c(0, 1))
    # 1 % at 0, 1 % at 1, the rest spread in between (was all 0 or 1)
    for (k in seq_len(ncol(v))) {
        expect_lt(mean(v[, k] == 0), 0.05)
        expect_lt(mean(v[, k] == 1), 0.05)
    }
})

test_that("the output datatype follows the values after the last op", {
    img <- .mif_img()
    v <- .vals(img)
    dt <- function(o) terra::datatype(o@raster_object)[[1L]]
    # out_max = 1 is not written as integers (was INT2U: all 0 or 1)
    out <- processData(img, imageProcessParam("percentile_stretch",
        out_max = 1))
    expect_identical(dt(out), "FLT4S")
    expect_gt(length(unique(.vals(out)[, "CD3"])), 100L)
    # 8-bit output: INT1U, the values as written in float rounded
    out8 <- processData(img, imageProcessParam("percentile_stretch",
        out_max = 255))
    expect_identical(dt(out8), "INT1U")
    # integer-preserving ops keep the integer type, gaussian included
    expect_identical(dt(processData(img, imageProcessParam("gaussian",
        sigma = 1))), "INT2U")
    expect_identical(dt(processData(img, imageProcessParam("tophat",
        radius = 2L))), "INT2U")
    expect_identical(dt(processData(img, thresholdParam("binarize",
        threshold = 2000))), "INT1U")
    expect_identical(dt(processData(img, imageProcessParam("deconvolve"))),
        "FLT4S")
    # NA output is float: an integer file has no NA (was NA -> 0)
    mm <- processData(img, thresholdParam("minmax", lower = 500,
        upper = 3000, values = FALSE))
    expect_identical(dt(mm), "FLT4S")
    out_na <- v < 500 | v > 3000
    expect_identical(is.na(unname(.vals(mm))), unname(out_na))
    # a whole-number clamp stays integer
    expect_identical(dt(processData(img, thresholdParam("minmax",
        lower = 500, upper = 3000))), "INT2U")
    # a given datatype wins
    expect_identical(dt(processData(img, imageProcessParam("percentile_stretch",
        out_max = 1), datatype = "FLT8S")), "FLT8S")
})

test_that("ops after an unknown op warn; an automatic threshold needs input", {
    img <- .mif_img()
    cu <- imageProcessParam("custom", fun = function(v, ctx) v / 2)
    expect_warning(processData(img, list(cu,
        imageProcessParam("percentile_stretch"))), "pixelOpState")
    expect_no_warning(processData(img, list(cu,
        imageProcessParam("percentile_stretch", max = 2000))))
    expect_error(processData(img, list(cu, thresholdParam("binarize"))),
        "automatic threshold")
})

test_that("processImages writes into the project of a disk-backed object", {
    skip_if_not_installed("GiottoDisk")
    td <- tempfile("proc_src_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    src <- GiottoDisk::gDirSource(td)
    g <- setGiotto(giotto(), .mif_img(), verbose = FALSE)
    g <- GiottoDisk::sourceWrite(src, g)
    vault <- GiottoDisk::getArtifactDumpDir(src)
    in_vault <- function(f) {
        startsWith(normalizePath(f), paste0(normalizePath(vault), "/"))
    }

    # one GeoTIFF in its own artifact directory
    g <- processImages(g, "mif", param = imageProcessParam("tophat",
        radius = 3L), name = "bg", verbose = FALSE)
    f <- getGiottoImage(g, name = "bg")@file_path
    expect_true(in_vault(f))

    # the tiles route (a stream run would not fit the budget): VRT and tiles
    # in one artifact directory
    g <- processImages(g, "mif", param = imageProcessParam("tophat",
        radius = 3L), name = "bg_tiles", memory_gb = 1e-5, verbose = FALSE)
    v <- getGiottoImage(g, name = "bg_tiles")@file_path
    expect_match(v, "\\.vrt$")
    expect_true(in_vault(v))
    expect_true(dir.exists(file.path(dirname(v), "bg_tiles_tiles")))
    expect_equal(unname(terra::values(getGiottoImage(g, name = "bg_tiles")[])),
        unname(terra::values(getGiottoImage(g, name = "bg")[])))

    # registered in place and kept by a snapshot
    GiottoDisk::snapshotSave(src, g, name = "s1", verbose = FALSE)
    for (x in c(f, v)) {
        expect_identical(unlist(src[basename(dirname(x)), "store"]), "IMAGE")
    }
    g2 <- suppressMessages(suppressWarnings(GiottoDisk::snapshotLoad(src)))
    img2 <- reconnect(getGiottoImage(g2, name = "bg_tiles"))
    expect_equal(unname(terra::values(img2[])),
        unname(terra::values(getGiottoImage(g, name = "bg")[])))

    # opt out: images of disk-backed objects stay out of the project
    withr::local_options(giotto.image_to_source = FALSE)
    g <- processImages(g, "mif", param = imageProcessParam("median"),
        name = "md", verbose = FALSE)
    expect_false(in_vault(getGiottoImage(g, name = "md")@file_path))
})
