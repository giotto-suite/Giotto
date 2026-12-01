# filterParam("variance"): drop features without variance, keep all cells.

.var_mat <- function() {
    set.seed(2)
    m <- matrix(rnorm(6L * 20L), nrow = 6L,
        dimnames = list(sprintf("f%d", 1:6), sprintf("c%02d", 1:20)))
    m["f2", ] <- 0
    m["f4", ] <- 3
    m["f5", 1] <- NA
    m
}

test_that("filterParam('variance') builds a varianceFilterParam", {
    p <- filterParam("variance")
    expect_s4_class(p, "varianceFilterParam")
    expect_true(methods::is(p, "filterParam"))
    expect_equal(p$min_var, 0)
    expect_error(filterParam("variance", min_var = -1))
})

test_that("variance filter keeps varying features and all cells", {
    m <- .var_mat()
    res <- filterData(m, filterParam("variance"))
    expect_equal(res$feats_keep, c("f1", "f3", "f6"))
    expect_equal(res$cells_keep, colnames(m))

    res_sp <- filterData(methods::as(m[-5, ], "dgCMatrix"),
        filterParam("variance"))
    expect_equal(res_sp$feats_keep, c("f1", "f3", "f6"))
})

test_that("min_var raises the bar", {
    m <- .var_mat()
    m["f6", ] <- m["f6", ] / 100
    res <- filterData(m, filterParam("variance", min_var = 0.01))
    expect_equal(res$feats_keep, c("f1", "f3"))
})

test_that("default filterParam behaviour is unchanged", {
    p <- filterParam(expression_threshold = 1, feat_det_in_min_cells = 2,
        min_det_feats_per_cell = 1)
    expect_s4_class(p, "defaultFilterParam")
    expect_null(p$min_var)
})

test_that("filterGiotto(param = filterParam('variance')) removes constant features", {
    m <- .var_mat()[-5, ]
    m <- abs(m)
    g <- suppressWarnings(createGiottoObject(
        expression = list(raw = m), verbose = FALSE))
    g2 <- filterGiotto(g, param = filterParam("variance"), verbose = FALSE)
    expect_equal(sort(featIDs(g2)), c("f1", "f3", "f6"))
    expect_equal(length(spatIDs(g2)), ncol(m))

    expect_error(
        filterGiotto(g, param = list(min_var = 0), verbose = FALSE),
        "param must be a filterParam"
    )
})
