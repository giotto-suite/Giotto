# The verbs' object-level methods name their input with `key =` (adr/0013).

g <- GiottoData::loadGiottoMini("visium", verbose = FALSE)

test_that("processData on an object reads raw by default and sets the result", {
    p <- normParam("library")
    by_key <- processData(g, p, key = "@expression/rna/raw/", name = "lib")
    by_default <- processData(g, p, name = "lib")
    expect_identical(getExpression(by_key, values = "lib")[],
        getExpression(by_default, values = "lib")[])
    expect_s4_class(processData(g, p, name = "lib", return_gobject = FALSE),
        "exprObj")
    # a pipeline of params, as processExpression() took
    out <- processData(g, list(normParam("library"), normParam("log")),
        name = "loglib")
    expect_true("loglib" %in% objManifest(out, slots = "expression", spat_unit = "cell", feat_type = "rna", output = "data.table")$name)
})

test_that("processExpression() is a deprecated wrapper over processData()", {
    rlang::local_options(lifecycle_verbosity = "warning")
    expect_warning(old <- processExpression(g, normParam("library"),
        name = "lib"), "deprecated")
    new <- processData(g, normParam("library"), name = "lib")
    expect_identical(getExpression(old, values = "lib")[],
        getExpression(new, values = "lib")[])
})

test_that("clusterData takes its input as a key; name params refine it", {
    p <- clusterParam("kmeans", centers = 3)
    set.seed(1)
    by_key <- clusterData(g, p, key = gkey(slot = "dimension_reduction",
        reduction_method = "pca", name = "pca"), output = "data.table")
    set.seed(1)
    by_old <- clusterData(g, p, what = "dimension_reduction",
        output = "data.table")
    expect_identical(by_key, by_old)
    # the call's selector wins over a key
    set.seed(1)
    by_both <- clusterData(g, p, key = "@expression/rna/normalized/",
        what = "dimension_reduction", output = "data.table")
    expect_identical(by_both, by_key)

    leiden <- clusterParam("leiden_igraph")
    set.seed(1)
    a <- clusterData(g, leiden, output = "data.table")
    set.seed(1)
    b <- clusterData(g, leiden, key = "@nn_network/rna/sNN.pca/sNN",
        output = "data.table")
    expect_identical(a, b)
})

test_that("a clusterData name param refines the key field by field", {
    p <- clusterParam("kmeans", centers = 3)
    k <- gkey(slot = "dimension_reduction", reduction_method = "pca",
        name = "pca")
    set.seed(1)
    a <- clusterData(g, p, key = k, dim_reduction_name = "custom_pca",
        output = "data.table")
    set.seed(1)
    b <- clusterData(g, p, key = gkey(slot = "dimension_reduction",
        reduction_method = "pca", name = "custom_pca"), output = "data.table")
    expect_identical(a, b)
})

test_that("a clusterData key naming no slot refines the default input", {
    p <- clusterParam("kmeans", centers = 3)
    set.seed(1)
    a <- clusterData(g, p, key = gkey(feat_type = "rna"),
        what = "dimension_reduction", output = "data.table")
    set.seed(1)
    b <- clusterData(g, p, what = "dimension_reduction", output = "data.table")
    expect_identical(a, b)
})
