test_that("constant expression has no high-expression cluster", {
    flat <- c(a = 2, b = 2, c = 2, d = 2)
    expect_identical(.kmeans_binarize(flat), c(a = 0, b = 0, c = 0, d = 0))
    expect_equal(.kmeans_binarize(c(0, 0, 4, 4)), c(0, 0, 1, 1))
})
