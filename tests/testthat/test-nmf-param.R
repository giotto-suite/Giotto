# nmfParam family: engines on in-memory matrices, and runNMF as its wrapper.
.nmf_fixture <- function(P = 60L, N = 300L, k = 3L) {
    set.seed(7)
    w <- matrix(stats::rexp(P * k), P, k)
    h <- matrix(stats::rexp(k * N), k, N)
    m <- Matrix::Matrix(w %*% h * matrix(stats::rbinom(P * N, 1, 0.3), P, N),
        sparse = TRUE)
    dimnames(m) <- list(paste0("g", seq_len(P)), paste0("c", seq_len(N)))
    methods::as(m, "CsparseMatrix")
}

test_that("nmfParam builds one class per engine", {
    expect_s4_class(nmfParam(), "autoNmfParam")
    expect_s4_class(nmfParam("rcppml"), "rcppmlNmfParam")
    expect_s4_class(nmfParam("als", k = 5), "alsNmfParam")
    expect_true(methods::is(nmfParam("als"), "reduceParam"))
    expect_identical(nmfParam("als", k = 5)$k, 5L)
    expect_error(nmfParam(k = 0))
})

test_that("ALS returns the reduceData NMF shape and reconstructs the data", {
    m <- .nmf_fixture()
    res <- reduceData(m, nmfParam("als", k = 3, seed = 1L))
    expect_identical(dim(res$coords), c(300L, 3L))
    expect_identical(dim(res$loadings), c(60L, 3L))
    expect_identical(rownames(res$coords), colnames(m))
    expect_identical(rownames(res$loadings), rownames(m))
    expect_true(all(res$coords >= 0) && all(res$loadings >= 0))
    expect_true(all(diff(res$d) <= 0))
    rel <- function(r) {
        sqrt(sum((as.matrix(m) - r$loadings %*% t(r$coords))^2)) /
            sqrt(sum(m@x^2))
    }
    # as close a fit as RcppML's, to within a few percent
    skip_if_not_installed("RcppML")
    expect_lt(rel(res), 1.05 * rel(reduceData(m, nmfParam("rcppml", k = 3))))
    # unscaled coordinates sum to 1 per factor
    res2 <- reduceData(m, nmfParam("als", k = 3, seed = 1L, scale = FALSE))
    expect_equal(unname(colSums(res2$coords)), rep(1, 3), tolerance = 1e-8)
})

test_that("ALS gives the same result for blocks of cells as for all cells", {
    m <- .nmf_fixture()
    f <- nmf_als_init(nrow(m), 3L, 1L)
    whole <- nmf_als_pass(f, m)
    idx <- split(seq_len(ncol(m)), rep(1:4, length.out = ncol(m)))
    parts <- lapply(idx, function(j) nmf_als_pass(f, m[, j, drop = FALSE]))
    expect_equal(Reduce(`+`, lapply(parts, `[[`, "CtC")), whole$CtC)
    expect_equal(Reduce(`+`, lapply(parts, `[[`, "XC")), whole$XC)
})

test_that("nmf_nnls solves non-negative least squares", {
    set.seed(3)
    A <- matrix(stats::rexp(40), 10, 4)
    b <- A %*% c(1, 0, 2, 0.5) + stats::rnorm(10, sd = 0.01)
    x <- nmf_nnls(crossprod(A), crossprod(A, b))
    expect_true(all(x >= 0))
    expect_equal(drop(x), c(1, 0, 2, 0.5), tolerance = 0.05)
})

test_that("dry_run returns the resolved engine with the same settings", {
    m <- .nmf_fixture()
    r <- reduceData(m, nmfParam("auto", k = 4, maxit = 7, dry_run = TRUE))
    expect_s4_class(r, "rcppmlNmfParam")
    expect_identical(r$k, 4L)
    expect_identical(r$maxit, 7L)
    expect_null(r$dry_run)
    expect_null(nmfParam("als", dry_run = TRUE)$dry_run)
})

test_that("auto uses RcppML in memory and runNMF is unchanged", {
    skip_if_not_installed("RcppML")
    skip_if_not_installed("GiottoData")
    m <- .nmf_fixture()
    a <- reduceData(m, nmfParam("auto", k = 3))
    r <- reduceData(m, nmfParam("rcppml", k = 3))
    expect_equal(a$coords, r$coords)
    g <- suppressMessages(GiottoData::loadGiottoMini("visium"))
    res <- runNMF(g, k = 3, return_gobject = FALSE, verbose = FALSE)
    expect_identical(dim(res$coords)[2], 3L)
    g2 <- runNMF(g, k = 3, method = "als", name = "nmf_als", verbose = FALSE)
    h <- g2@parameters[[length(g2@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "alsNmfParam")
    g3 <- runNMF(g, k = 3, name = "nmf_auto", verbose = FALSE)
    h <- g3@parameters[[length(g3@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "rcppmlNmfParam")
})
