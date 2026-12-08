# filterParam("outlier"): per-cell QC on continuous values (image
# intensities, polygon shape), through filterData() and filterGiotto().

.out_mat <- function() {
    set.seed(1)
    n <- 200L
    m <- rbind(DAPI = c(stats::rnorm(n - 4L, 100, 10), 5, 6, 400, 500),
        CD45 = stats::rnorm(n, 10, 2))
    colnames(m) <- sprintf("c%03d", seq_len(n))
    m
}

test_that("percentile rule cuts at quantiles, like mifr", {
    m <- .out_mat()
    r <- filterData(m, filterParam("outlier", values = "DAPI",
        rule = "percentile", lower = 5))
    v <- m["DAPI", ]
    expect_identical(r$cells_keep, colnames(m)[v >= stats::quantile(v, 0.05)])
    expect_identical(r$feats_keep, rownames(m))
    r2 <- filterData(m, filterParam("outlier", values = "DAPI",
        rule = "percentile", lower = 5, upper = 99.9))
    expect_identical(r2$cells_keep, colnames(m)[v >= stats::quantile(v, 0.05) &
        v <= stats::quantile(v, 0.999)])
})

test_that("mad rule removes outliers by side", {
    m <- .out_mat()
    v <- m["DAPI", ]
    z <- (v - stats::median(v)) / stats::mad(v)
    both <- filterData(m, filterParam("outlier", values = "DAPI", nmads = 3))
    expect_identical(both$cells_keep, colnames(m)[abs(z) <= 3])
    lo <- filterData(m, filterParam("outlier", values = "DAPI",
        side = "lower", nmads = 3))
    expect_identical(lo$cells_keep, colnames(m)[z >= -3])
    expect_true(all(c("c199", "c200") %in% lo$cells_keep))
    expect_false(any(c("c197", "c198") %in% lo$cells_keep))
    lz <- filterData(m, filterParam("outlier", values = "DAPI", log = TRUE))
    lv <- log(v)
    expect_identical(lz$cells_keep,
        colnames(m)[abs(lv - stats::median(lv)) / stats::mad(lv) <= 3])
})

test_that("several values apply in order, each on the survivors", {
    m <- .out_mat()
    p <- filterParam("outlier", values = c("DAPI", "CD45"),
        rule = "percentile", lower = 10)
    r <- filterData(m, p)
    v1 <- m["DAPI", ]
    k1 <- v1 >= stats::quantile(v1, 0.1)
    v2 <- m["CD45", k1]
    k2 <- v2 >= stats::quantile(v2, 0.1)
    expect_identical(r$cells_keep, colnames(m)[k1][k2])
    # combine = "mean" tests the per-cell mean once
    rc <- filterData(m, filterParam("outlier", values = c("DAPI", "CD45"),
        combine = "mean", side = "upper", nmads = 3.5))
    mv <- colMeans(m)
    zc <- (mv - stats::median(mv)) / stats::mad(mv)
    expect_identical(rc$cells_keep, colnames(m)[zc <= 3.5])
})

test_that("missing values are removed; bad params are errors", {
    m <- .out_mat()
    m["DAPI", 1] <- NA
    r <- filterData(m, filterParam("outlier", values = "DAPI", nmads = 10))
    expect_false("c001" %in% r$cells_keep)
    expect_error(filterParam("outlier"), "values")
    expect_error(filterParam("outlier", values = "DAPI",
        rule = "percentile"), "lower")
    expect_error(filterParam("outlier", values = 1), "feature names")
    expect_error(filterData(m, filterParam("outlier", values = "CD3")),
        "not found")
    expect_error(filterData(m, filterParam("outlier",
        values = svkey("area"))), "context")
})

test_that("filterGiotto filters on metadata through svkeys, per group", {
    m <- .out_mat()
    g <- gwith_options(list(giotto.verbose = FALSE, giotto.use_conda = FALSE,
            giotto.no_python_warn = TRUE), {
        createGiottoObject(expression = m, verbose = FALSE)
    })
    area <- c(stats::rnorm(198, 50, 5), 500, 2)
    core <- rep(c("A", "B"), each = 100)
    g <- addCellMetadata(g, new_metadata = data.table::data.table(
        cell_ID = colnames(m), area = area, core = core),
        by_column = TRUE, column_cell_ID = "cell_ID")
    g2 <- filterGiotto(g, expression_values = "raw", verbose = FALSE,
        param = filterParam("outlier", values = svkey("area"), log = TRUE))
    keep <- spatIDs(g2)
    la <- log(area)
    ref <- colnames(m)[abs(la - stats::median(la)) / stats::mad(la) <= 3]
    expect_setequal(keep, ref)
    expect_false(any(c("c199", "c200") %in% keep))
    # cut-offs within each core
    g3 <- filterGiotto(g, expression_values = "raw", verbose = FALSE,
        param = filterParam("outlier", values = "DAPI", rule = "percentile",
            lower = 10, by = svkey("core")))
    v <- m["DAPI", ]
    ref <- unlist(lapply(c("A", "B"), function(k) {
        i <- core == k
        colnames(m)[i][v[i] >= stats::quantile(v[i], 0.1)]
    }))
    expect_setequal(spatIDs(g3), ref)
    # tag instead of remove
    g4 <- filterGiotto(g, expression_values = "raw", verbose = FALSE,
        tag_cells = TRUE, param = filterParam("outlier",
            values = svkey("area"), log = TRUE))
    meta <- getCellMetadata(g4, output = "data.table")
    expect_equal(sum(meta$tag), length(colnames(m)) - length(keep))
})
