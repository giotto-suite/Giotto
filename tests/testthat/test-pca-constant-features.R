# Scaled PCA leaves out features with zero variance (they would divide by 0
# and fill the matrix with NaN) and warns; unscaled PCA keeps them.

.const_mats <- function(seed = 1L) {
    set.seed(seed)
    m <- matrix(rpois(30L * 80L, 4L) + 0, nrow = 30L,
        dimnames = list(sprintf("g%02d", 1:30), sprintf("c%03d", 1:80)))
    with_const <- rbind(m, zero = 0, five = 5)
    list(m = m, with_const = with_const)
}

test_that("reduceData drops constant features when scaling", {
    x <- .const_mats()
    p <- pcaParam("exact", ncp = 5L)
    ref <- reduceData(x$m, p)
    expect_warning(
        res <- reduceData(x$with_const, p),
        "2 feature\\(s\\).*zero, five"
    )
    expect_equal(abs(res$u), abs(ref$u))
    expect_equal(rownames(res$v), rownames(x$m))
    expect_false(anyNA(res$u))

    # same for sparse input
    expect_warning(
        res_sp <- reduceData(methods::as(x$with_const, "dgCMatrix"), p),
        "2 feature"
    )
    expect_equal(abs(res_sp$u), abs(ref$u))
})

test_that("unscaled PCA keeps constant features without a warning", {
    x <- .const_mats()
    p <- pcaParam("exact", ncp = 5L, scale = FALSE)
    expect_no_warning(res <- reduceData(x$with_const, p))
    expect_equal(nrow(res$v), nrow(x$with_const))
    expect_equal(abs(res$u), abs(reduceData(x$m, p)$u))
})

test_that("all-constant input errors with a clear message", {
    m <- matrix(1, 4, 10, dimnames = list(letters[1:4], LETTERS[1:10]))
    expect_error(
        reduceData(m, pcaParam("exact", ncp = 2L)),
        "none of the 4 features vary"
    )
})

test_that("rev = TRUE scales rows and drops constant rows", {
    x <- .const_mats()
    expect_warning(
        res <- .run_pca_biocsingular(x$with_const, ncp = 4L,
            BSPARAM = "exact", rev = TRUE),
        "zero, five"
    )
    ref <- .run_pca_biocsingular(x$m, ncp = 4L, BSPARAM = "exact",
        rev = TRUE)
    expect_equal(abs(res$coords), abs(ref$coords))
    expect_equal(abs(res$loadings), abs(ref$loadings))
})

test_that("feature PCA drops constant cells when scaling", {
    x <- .const_mats()
    xc <- cbind(x$m, flat = 3)
    expect_warning(
        res <- .run_pca_biocsingular(xc, ncp = 4L, BSPARAM = "exact"),
        "flat"
    )
    ref <- .run_pca_biocsingular(x$m, ncp = 4L, BSPARAM = "exact")
    expect_equal(abs(res$coords), abs(ref$coords))
})

test_that("factominer drops constant features when scaling", {
    skip_if_not_installed("FactoMineR")
    x <- .const_mats()
    expect_warning(
        res <- .run_pca_factominer(t(x$with_const), ncp = 4L),
        "2 feature"
    )
    ref <- .run_pca_factominer(t(x$m), ncp = 4L)
    expect_equal(abs(res$coords), abs(ref$coords))
})

test_that("IterableMatrix drops constant features and matches dense", {
    skip_if_not_installed("BPCells")
    x <- .const_mats()
    bp <- methods::as(methods::as(x$with_const, "dgCMatrix"),
        "IterableMatrix")
    expect_warning(
        res <- .run_pca_biocsingular(bp, ncp = 4L),
        "2 feature"
    )
    expect_false(anyNA(res$coords))
    expect_equal(rownames(res$loadings), rownames(x$m))
})

test_that("runPCA on a giotto object warns and stores finite coordinates", {
    x <- .const_mats()
    g <- suppressWarnings(createGiottoObject(
        expression = list(raw = x$with_const), verbose = FALSE))
    expect_warning(
        g <- runPCA(g, expression_values = "raw", feats_to_use = NULL,
            ncp = 5L, verbose = FALSE),
        "2 feature"
    )
    coords <- getDimReduction(g, reduction_method = "pca", name = "pca",
        output = "matrix")
    expect_equal(dim(coords), c(80L, 5L))
    expect_false(anyNA(coords))
})
