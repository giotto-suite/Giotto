# Stereo-seq square bins: placed at their center, with their grid position as
# cell metadata.

.bin100_gef <- function() {
    list(bins = data.table::data.table(x = c(0L, 100L, 0L), y = c(0L, 0L, 200L),
        bin_ID = 1:3))
}

test_that("bins are placed at their center", {
    for (neg in c(TRUE, FALSE)) {
        sl <- .stereoseq_build_spatlocs(.bin100_gef(), "bin", negative_y = neg,
            spat_unit = "bin100", verbose = FALSE)
        dt <- sl[]
        expect_identical(dt$cell_ID, c("bin_1", "bin_2", "bin_3"))
        expect_equal(dt$x_index, c(50, 150, 50))
        expect_equal(dt$y_index, if (neg) c(-50, -50, -250) else c(50, 50, 250))
    }
    sl <- .stereoseq_build_spatlocs(.bin100_gef(), "bin", negative_y = TRUE,
        spat_unit = "my_bins", bin_size = "bin100", verbose = FALSE)
    expect_equal(sl[]$x_index, c(50, 150, 50))
})

test_that("cells keep their gef coordinates", {
    gef <- list(cellDT = data.table::data.table(id = 0:1, x = c(146L, 143L),
        y = c(44L, 188L)))
    sl <- .stereoseq_build_spatlocs(gef, "cell", negative_y = TRUE,
        spat_unit = "cell", verbose = FALSE)
    expect_equal(sl[]$x_index, c(146, 143))
    expect_equal(sl[]$y_index, c(-44, -188))
})

test_that("a bin's grid position is its lowest x and y over the bin size", {
    grid <- .stereoseq_bin_grid(.bin100_gef()$bins, "bin100")
    expect_identical(grid$cell_ID, c("bin_1", "bin_2", "bin_3"))
    expect_identical(grid$array_row, c(0L, 0L, 2L))
    expect_identical(grid$array_col, c(0L, 1L, 0L))
})
