# Marker positivity: histThreshold(method = "peak" / "gmm") and the binarize
# options fixed, sigma, by and the "thresholds" attribute.

.mk_marker <- function(seed) {
    set.seed(seed)
    round(c(stats::rnorm(3000, 0, 0.4), stats::rnorm(400, 2.5, 0.6)), 4)
}
.exact_hist <- function(v) {
    h <- table(v)
    list(value = as.numeric(names(h)), count = as.vector(h))
}

test_that("peak matches mifr's find_threshold()", {
    # golden values from mifr find_threshold(v, sigma) (sigma 6 and 4)
    golden <- rbind(c(1.579748952717, 1.048977745145),
        c(2.052864135619, 1.413651380413),
        c(2.129542052225, 1.424606694817))
    for (s in 1:3) {
        h <- .exact_hist(.mk_marker(s))
        expect_equal(histThreshold(h$value, h$count, method = "peak",
            sigma = 6), golden[s, 1], tolerance = 1e-10)
        expect_equal(histThreshold(h$value, h$count, method = "peak",
            sigma = 4), golden[s, 2], tolerance = 1e-10)
    }
    # no usable range: median + sigma * IQR / 1.349
    v <- c(rep(-1, 50), seq(-3, -2, length.out = 100))
    h <- .exact_hist(v)
    q <- stats::quantile(v, c(0.25, 0.5, 0.75))
    expect_equal(histThreshold(h$value, h$count, method = "peak", sigma = 6),
        unname(q[2] + 6 * (q[3] - q[1]) / 1.349))
})

test_that("gmm cuts where the two components cross", {
    set.seed(2)
    v <- round(c(stats::rnorm(5000, 0, 1), stats::rnorm(5000, 6, 1)), 3)
    h <- .exact_hist(v)
    expect_equal(histThreshold(h$value, h$count, method = "gmm"), 3,
        tolerance = 0.05)
    # unequal weights move the cut toward the smaller component
    v2 <- round(c(stats::rnorm(9000, 0, 1), stats::rnorm(1000, 6, 1)), 3)
    h2 <- .exact_hist(v2)
    t2 <- histThreshold(h2$value, h2$count, method = "gmm")
    expect_gt(t2, 3)
    expect_lt(t2, 6)
})

.mk_mat <- function() {
    m <- rbind(CD3 = .mk_marker(1), CD8 = .mk_marker(2) * 2)
    colnames(m) <- sprintf("c%04d", seq_len(ncol(m)))
    m
}

test_that("binarize with peak: per-marker sigma, fixed, thresholds", {
    m <- .mk_mat()
    b <- processData(m, thresholdParam("binarize", threshold = "peak",
        sigma = c(CD8 = 4, 6)))
    thr <- attr(b, "thresholds")
    expect_identical(names(thr), c("CD3", "CD8"))
    h1 <- .exact_hist(m["CD3", ])
    h2 <- .exact_hist(m["CD8", ])
    expect_equal(thr[["CD3"]], histThreshold(h1$value, h1$count,
        method = "peak", sigma = 6))
    expect_equal(thr[["CD8"]], histThreshold(h2$value, h2$count,
        method = "peak", sigma = 4))
    expect_identical(unname(b["CD3", ]), as.integer(m["CD3", ] > thr[["CD3"]]))
    # fixed overrides one marker
    bf <- processData(m, thresholdParam("binarize", threshold = "peak",
        fixed = c(CD8 = 1)))
    expect_identical(attr(bf, "thresholds")[["CD8"]], 1)
    expect_identical(unname(bf["CD8", ]), as.integer(m["CD8", ] > 1))
    # numeric thresholds by name
    bn <- processData(m, thresholdParam("binarize",
        threshold = c(CD8 = 2, CD3 = 1)))
    expect_identical(unname(bn["CD8", ]), as.integer(m["CD8", ] > 2))
    expect_error(processData(m, thresholdParam("binarize",
        threshold = c(CD8 = 2, CD4 = 1))), "no threshold for: CD3")
    expect_error(processData(m, thresholdParam("binarize", threshold = "peak",
        fixed = c(CD4 = 1))), "not in the data")
    expect_error(thresholdParam("binarize", threshold = "peak",
        fixed = 1), "named")
})

test_that("binarize by group finds thresholds within each group", {
    m <- .mk_mat()
    core <- rep(c("A", "B"), length.out = ncol(m))
    g <- gwith_options(list(giotto.verbose = FALSE, giotto.use_conda = FALSE,
            giotto.no_python_warn = TRUE), {
        createGiottoObject(expression = m, verbose = FALSE)
    })
    g <- addCellMetadata(g, new_metadata = data.table::data.table(
        cell_ID = colnames(m), core = core), by_column = TRUE,
        column_cell_ID = "cell_ID")
    p <- thresholdParam("binarize", threshold = "peak", by = svkey("core"))
    g <- processExpression(g, p, name = "binarized",
        expression_values = "raw")
    b <- getExpression(g, values = "binarized", output = "matrix")
    for (k in c("A", "B")) {
        i <- core == k
        ref <- processData(m[, i], thresholdParam("binarize",
            threshold = "peak"))
        expect_equal(as.matrix(b[, colnames(m)[i]]), as.matrix(ref),
            ignore_attr = TRUE)
    }
    bp <- processData(m, p, context = g)
    expect_identical(dim(attr(bp, "thresholds")), c(2L, 2L))
    expect_error(processData(m, p), "context")
    expect_error(thresholdParam("binarize", by = "core"), "svkey")
})

test_that("minmax quantile clamps each feature at its own quantiles", {
    m <- .mk_mat()
    out <- processData(m, thresholdParam("minmax", quantile = c(NA, 0.99)))
    for (r in rownames(m)) {
        v <- m[r, ]
        expect_equal(out[r, ], pmin(v, stats::quantile(v, 0.99,
            names = FALSE)))
    }
    both <- processData(m, thresholdParam("minmax",
        quantile = c(0.01, 0.99)))
    v <- m["CD8", ]
    q <- stats::quantile(v, c(0.01, 0.99), names = FALSE)
    expect_equal(both["CD8", ], pmax(pmin(v, q[2]), q[1]))
    # sparse input stays sparse when zero is inside the range
    sp <- Matrix::Matrix(abs(m) * (abs(m) > 1), sparse = TRUE)
    so <- processData(sp, thresholdParam("minmax", quantile = c(NA, 0.99)))
    expect_s4_class(so, "dgCMatrix")
    expect_equal(as.matrix(so), as.matrix(processData(as.matrix(sp),
        thresholdParam("minmax", quantile = c(NA, 0.99)))))
    expect_error(thresholdParam("minmax", quantile = c(NA, NA)), "probability")
})
