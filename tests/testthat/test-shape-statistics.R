# addStatistics(stats = "shape"): perimeter, circularity and elongation of the
# polygons, written to the cell metadata next to "area".

.shape_gobject <- function() {
    circ <- data.table::data.table(circleVertices(5, 360))
    circ <- terra::vect(as.matrix(circ[, c("x", "y")]), type = "polygons")
    sq <- terra::as.polygons(terra::ext(20, 30, 0, 10))
    rect <- terra::as.polygons(terra::ext(40, 60, 0, 10))
    p <- rbind(circ, sq, rect)
    p$poly_ID <- c("circle", "square", "rect")
    gpoly <- createGiottoPolygon(p, name = "cell", verbose = FALSE)
    gwith_options(list(giotto.verbose = FALSE, giotto.use_conda = FALSE,
            giotto.no_python_warn = TRUE), {
        g <- createGiottoObject(expression = matrix(1, 1, 3,
            dimnames = list("x", c("circle", "square", "rect"))),
            verbose = FALSE)
        setGiotto(g, gpoly, verbose = FALSE)
    })
}

test_that("shape statistics match known shapes", {
    g <- addStatistics(.shape_gobject(), stats = c("area", "shape"),
        verbose = FALSE)
    m <- getCellMetadata(g, output = "data.table")
    data.table::setkeyv(m, "cell_ID")
    expect_true(all(c("area", "perimeter", "circularity", "elongation") %in%
        names(m)))
    expect_equal(m["square", perimeter], 40)
    expect_equal(m["square", circularity], pi / 4)
    expect_equal(m["square", elongation], 1)
    expect_equal(m["rect", perimeter], 60)
    expect_equal(m["rect", elongation], 2)
    expect_equal(m["circle", circularity], 1, tolerance = 1e-3)
    # vertex-based: a sampled circle is within 1% of 1
    expect_equal(m["circle", elongation], 1, tolerance = 0.01)
    expect_equal(m["circle", area], pi * 25, tolerance = 1e-3)
})

test_that("shape alone adds no area; return_gobject = FALSE gives the table", {
    g <- addStatistics(.shape_gobject(), stats = "shape", verbose = FALSE)
    m <- getCellMetadata(g, output = "data.table")
    expect_false("area" %in% names(m))
    expect_true("circularity" %in% names(m))
    res <- addStatistics(.shape_gobject(), stats = "shape",
        return_gobject = FALSE, verbose = FALSE)
    expect_true(is.list(res))
})

test_that("area and shape go to the cell metadata of `spat_unit`", {
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("vizgen", verbose = FALSE)
    new <- c("area", "perimeter", "circularity", "elongation")
    g2 <- addStatistics(g, spat_unit = "aggregate", stats = c("area", "shape"),
        verbose = FALSE)
    agg <- getCellMetadata(g2, spat_unit = "aggregate",
        output = "data.table")
    z0 <- getCellMetadata(g2, spat_unit = "z0", output = "data.table")
    expect_true(all(new %in% names(agg)))
    expect_false(any(new %in% names(z0)))
    expect_false(anyNA(agg$area))
    # the aggregate polygons' areas, by cell ID
    ref <- expanse(getPolygonInfo(g, polygon_name = "aggregate",
        return_giottoPolygon = TRUE), output = "data.table")
    expect_equal(agg[ref, on = "cell_ID", area], ref$area)

    res <- addStatistics(g, spat_unit = "aggregate", stats = "shape",
        return_gobject = FALSE, verbose = FALSE)
    expect_setequal(res$poly_stats$cell_ID,
        spatIDs(g, spat_unit = "aggregate"))
})
