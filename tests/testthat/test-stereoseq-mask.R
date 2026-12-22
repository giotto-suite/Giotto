# Stereo-seq tissue mask polygons: y is the mask's row, negated with
# negative_y = TRUE, as the gef spatial locations. Masks with and without
# georeferencing (a plain TIFF, as SAW writes) give the same polygons.

.stereoseq_mask_file <- function(georeferenced) {
    m <- matrix(0L, nrow = 100L, ncol = 100L)
    m[1:10, 1:20] <- 1L
    f <- tempfile(fileext = ".tif")
    terra::writeRaster(terra::rast(m), f, datatype = "INT1U",
        gdal = if (!georeferenced) "PROFILE=BASELINE" else "")
    if (!georeferenced) unlink(paste0(f, ".aux.xml"))
    f
}

test_that("mask polygons keep the mask's first row at y = 0 with negative_y", {
    skip_if_not_installed("terra")
    for (geo in c(TRUE, FALSE)) {
        f <- .stereoseq_mask_file(geo)
        p <- suppressWarnings(.stereoseq_mask(f, negative_y = TRUE, verbose = FALSE))
        expect_equal(unname(as.vector(terra::ext(as.terra(p)))), c(0, 20, -10, 0))
        cen <- terra::crds(terra::centroids(as.terra(p)))
        expect_equal(unname(cen[1L, ]), c(10, -5))
        unlink(c(f, paste0(f, ".aux.xml")))
    }
})

test_that("mask polygons count y from the mask's first row without negative_y", {
    skip_if_not_installed("terra")
    for (geo in c(TRUE, FALSE)) {
        f <- .stereoseq_mask_file(geo)
        p <- suppressWarnings(.stereoseq_mask(f, negative_y = FALSE, verbose = FALSE))
        expect_equal(unname(as.vector(terra::ext(as.terra(p)))), c(0, 20, 0, 10))
        unlink(c(f, paste0(f, ".aux.xml")))
    }
})
