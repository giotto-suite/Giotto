test_that("truncated PCA retains total variance through scree plotting", {
    rlang::local_options(lifecycle_verbosity = "quiet")
    GiottoUtils::local_seed(28)
    expr <- matrix(rnorm(15 * 20, mean = 3), nrow = 15)
    rownames(expr) <- paste0("feature", seq_len(nrow(expr)))
    colnames(expr) <- paste0("sample", seq_len(ncol(expr)))
    g <- createGiottoObject(expression = expr)
    full_eigs <- stats::prcomp(t(expr), center = TRUE, scale. = FALSE)$sdev^2
    expected_total <- sum(full_eigs)

    fitted <- runPCA(g,
        expression_values = "raw", feats_to_use = NULL, method = "exact",
        center = TRUE, scale_unit = FALSE, ncp = 5, verbose = FALSE
    )
    misc <- methods::slot(getDimReduction(fitted), "misc")
    expect_equal(misc$eigenvalues, full_eigs[seq_len(5)])
    expect_equal(misc$total_variance, expected_total)
    expect_lt(sum(misc$eigenvalues) / misc$total_variance, 1)

    testthat::local_mocked_bindings(
        create_screeplot = function(eigs, ncp, ylim, total_variance = NULL) list(eigs, total_variance),
        .package = "Giotto"
    )
    plot_args <- list(
        expression_values = "raw", feats_to_use = NULL, method = "exact", ncp = 5,
        center = TRUE, scale_unit = FALSE, verbose = FALSE,
        show_plot = FALSE, save_plot = FALSE, return_plot = TRUE
    )
    expect_equal(do.call(screePlot, c(list(gobject = fitted), plot_args)), list(full_eigs[1:5], expected_total))

    # Exercise the on-demand branch with an accessor that reports a missing PCA as NULL.
    on_demand <- screePlot
    lookup <- new.env(parent = environment(on_demand))
    lookup$getDimReduction <- function(...) NULL
    environment(on_demand) <- lookup
    expect_equal(do.call(on_demand, c(list(gobject = g), plot_args)), list(full_eigs[1:5], expected_total))
})

test_that("PCA total matches complete variance under supported preprocessing", {
    GiottoUtils::local_seed(41)
    x <- matrix(rnorm(10 * 12, mean = 2), nrow = 10)
    for (center in c(FALSE, TRUE)) {
        for (scale in c(FALSE, TRUE)) {
            ref <- stats::prcomp(x, center = center, scale. = scale)$sdev^2
            result <- Giotto:::.run_pca_biocsingular(x,
                ncp = 3, center = center, scale = scale,
                BSPARAM = "exact", set_seed = FALSE
            )
            expect_equal(result$eigenvalues, ref[1:3])
            expect_equal(result$total_variance, sum(ref))
        }
    }

    expected <- sum(stats::prcomp(t(x), center = TRUE, scale. = FALSE)$sdev^2)
    result <- Giotto:::.run_pca_biocsingular(Matrix::Matrix(x, sparse = TRUE),
        ncp = 3, center = TRUE, scale = FALSE, rev = TRUE,
        BSPARAM = "exact", set_seed = FALSE
    )
    expect_equal(result$total_variance, expected)

    result <- Giotto:::.run_pca_biocsingular(cbind(x, 0),
        ncp = 3, center = TRUE, scale = TRUE, BSPARAM = "exact", set_seed = FALSE
    )
    expect_equal(result$total_variance, ncol(x))
})

test_that("numeric centering and scaling match full PCA for dense and sparse matrices", {
    GiottoUtils::local_seed(44)
    x <- matrix(rpois(20 * 8, 2), nrow = 20)
    x[, 1] <- x[, 1] + 1e8
    center <- colMeans(x) + seq(0.25, 2, length.out = ncol(x))
    scale <- c(0, 1, 2, 4, 5, 3, 1, 2)
    ref <- stats::prcomp(x, center = center, scale. = replace(scale, scale == 0, 1))$sdev^2
    sparse <- Matrix::Matrix(x, sparse = TRUE)
    for (input in list(x, Matrix::Matrix(x, sparse = FALSE), sparse, as(sparse, "TsparseMatrix"))) {
        result <- Giotto:::.run_pca_biocsingular(input,
            ncp = 3, center = center, scale = scale, BSPARAM = "exact", set_seed = FALSE
        )
        expect_equal(result$eigenvalues, ref[1:3])
        expect_equal(result$total_variance, sum(ref))
    }
})

test_that("delayed matrices use their complete variance when available", {
    skip_if_not_installed("DelayedArray")
    GiottoUtils::local_seed(46)
    x <- matrix(rnorm(10 * 12, mean = 2), nrow = 10)
    expected <- sum(stats::prcomp(t(x), center = TRUE, scale. = FALSE)$sdev^2)
    result <- Giotto:::.run_pca_biocsingular(DelayedArray::DelayedArray(x),
        ncp = 3, center = TRUE, scale = FALSE, rev = TRUE,
        BSPARAM = "exact", set_seed = FALSE
    )
    expect_equal(result$total_variance, expected)
})

test_that("scree bars use total variance and retain the legacy fallback", {
    screeplot <- create_screeplot
    plotting <- new.env(parent = environment(screeplot))
    plotting$plot_grid <- function(plotlist, ...) plotlist
    environment(screeplot) <- plotting

    supplied <- screeplot(c(5, 3), total_variance = 10)
    expect_equal(supplied[[1]]$layers[[1]]$data$var_expl, c(50, 30))
    expect_equal(supplied[[2]]$layers[[1]]$data$var_expl_cum, c(50, 80))
    legacy <- screeplot(c(5, 3))
    expect_equal(legacy[[2]]$layers[[1]]$data$var_expl_cum, c(62.5, 100))
    expect_error(screeplot(c(0, 0), total_variance = 0), "undefined for zero total variance")
    expect_error(screeplot(c(0, 0)), "undefined for zero total variance")
})
