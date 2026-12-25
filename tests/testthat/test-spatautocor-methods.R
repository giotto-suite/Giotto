# The spatAutoCorParam compositions: each method equals its blocks run by
# hand, the weight-matrix path equals terra's statistic, and the giotto
# entry points run end to end on the visium mini object.

.sm_fixture <- function(G = 5L, N = 70L, seed = 3L) {
    set.seed(seed)
    xy <- cbind(runif(N), runif(N))
    nn <- dbscan::kNN(xy, k = 4)$id
    a <- rep(seq_len(N), 4); b <- as.vector(nn)
    e <- unique(data.frame(from = pmin(a, b), to = pmax(a, b)))
    ids <- paste0("c", seq_len(N))
    lam <- cbind(8 * xy[, 1], matrix(3, N, G - 1))
    m <- Matrix::Matrix(t(matrix(rpois(N * G, lam), N)), sparse = TRUE) * 1
    dimnames(m) <- list(paste0("g", seq_len(G)), ids)
    list(m = m, net = data.frame(from = ids[e$from], to = ids[e$to]), xy = xy)
}

test_that("moran and geary params are the edge stats plus the statistic", {
    skip_if_not_installed("dbscan")
    f <- .sm_fixture()
    st <- GiottoGenerics::analyzeData(f$m, GiottoClass::edgeStatsParam(),
                                   network = f$net)
    for (case in list(list("moran", .moran_test), list("geary", .geary_test))) {
        got <- analyzeData(f$m, spatAutoCorParam(case[[1]]), network = f$net)
        ref <- case[[2]](st)
        ref <- ref[match(got$feats, ref$feats)]
        expect_equal(got$statistic, ref$statistic)
        expect_equal(got$adj.p.value,
                     p.adjust(ref$p.value, "fdr")[seq_len(nrow(ref))])
        expect_false(is.unsorted(rev(got$z)))
    }
    expect_equal(analyzeData(f$m, spatAutoCorParam("moran"), network = f$net)$feats[1],
                 "g1")
})

test_that("the binspect param binarizes, then counts joins", {
    skip_if_not_installed("dbscan")
    f <- .sm_fixture()
    for (rule in c("kmeans", "rank")) {
        b <- processData(f$m, thresholdParam("binarize", threshold = rule))
        ref <- .joincount_test(GiottoGenerics::analyzeData(b,
            GiottoClass::edgeStatsParam(), network = f$net))
        got <- analyzeData(f$m, spatAutoCorParam("binspect", bin_method = rule),
                           network = f$net)
        ref <- ref[match(got$feats, ref$feats)]
        expect_equal(got$statistic, ref$statistic)
        expect_equal(got$n_on, ref$n_on)
    }
})

test_that("the weight-matrix path equals terra's statistic for any W", {
    skip_if_not_installed("dbscan")
    f <- .sm_fixture()
    N <- ncol(f$m)
    W <- matrix(0, N, N)
    W[cbind(match(f$net$from, colnames(f$m)), match(f$net$to, colnames(f$m)))] <- 1
    W <- W + t(W)
    W <- W / rowSums(W)  # row-standardised, so asymmetric
    vals <- t(as.matrix(f$m))
    for (method in c("moran", "geary")) {
        got <- .spat_autocor_weights(vals, colnames(vals), W, method)
        ref <- apply(vals, 2, function(v) terra::autocor(v, W, method))
        expect_equal(got$statistic[match(names(ref), got$feats)], unname(ref))
    }
})

test_that("binSpect fast and the giotto method agree on a mini object", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    p <- spatAutoCorParam("binspect")
    res <- analyzeData(g, p, spatial_network_name = "Delaunay_network")
    expect_equal(nrow(res), nrow(getExpression(g, values = "normalized",
        output = "matrix")))
    expect_equal(binSpect(g, implementation = "fast", verbose = FALSE), res)

    g2 <- binSpect(g, implementation = "fast", return_gobject = TRUE)
    fm <- getFeatureMetadata(g2, output = "data.table")
    expect_true(all(c("binSpect.pval", "binspect.z", "binspect.padj") %in% names(fm)))
    expect_equal(fm$binSpect.pval[match(res$feats, fm$feat_ID)], res$adj.p.value)
})

test_that("spatialAutoCor is the analyzeData call, and joincount is binspect", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    expect_equal(spatialAutoCor(g, method = "moran", return_gobject = FALSE),
                 analyzeData(g, spatAutoCorParam("moran")))
    expect_equal(spatialAutoCor(g, method = "joincount", return_gobject = FALSE),
                 spatialAutoCor(g, method = "binspect", return_gobject = FALSE))
    expect_s4_class(spatAutoCorParam("joincount"), "binSpectParam")
    g2 <- spatialAutoCor(g, method = "joincount")
    fm <- getFeatureMetadata(g2, output = "data.table")
    expect_true(all(c("binspect.z", "binspect.padj", "binSpect.pval") %in% names(fm)))
})

test_that("analyzeData on a giotto object returns the table and writes nothing", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    res <- analyzeData(g, spatAutoCorParam("moran"))
    expect_s3_class(res, "data.table")
    expect_false("return_gobject" %in%
        names(formals(selectMethod("analyzeData", c("giotto", "moranParam")))))
})

test_that("binSpect defaults to the fast path and falls back for legacy arguments", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    fast <- binSpect(g, verbose = FALSE)
    expect_equal(fast, spatialAutoCor(g, method = "binspect",
                                      return_gobject = FALSE))
    legacy <- binSpect(g, implementation = "data.table", verbose = FALSE)
    expect_true(all(c("p.value", "estimate", "score") %in% names(legacy)))
    expect_message(hub <- binSpect(g, calc_hub = TRUE, verbose = TRUE),
                   "legacy implementation")
    expect_true("score" %in% names(hub))
})

test_that("subset_feats and feats test a subset with each feature's own statistic", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    full <- binSpect(g, verbose = FALSE)
    some <- full$feats[c(3, 10, 50, 200)]
    sub <- binSpect(g, subset_feats = some, verbose = FALSE)
    expect_setequal(sub$feats, some)
    ref <- full[match(sub$feats, full$feats)]
    expect_equal(sub$statistic, ref$statistic)
    expect_equal(sub$z, ref$z)
    expect_equal(spatialAutoCor(g, "moran", feats = some, return_gobject = FALSE)$feats |> sort(),
                 sort(some))
    expect_error(spatialAutoCor(g, "moran", feats = "nope", return_gobject = FALSE),
                 "none of `feats`")
})

test_that("spatialAutoCor(param = ) matches the method route", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    expect_equal(
        spatialAutoCor(g, param = spatAutoCorParam("moran"),
            return_gobject = FALSE),
        spatialAutoCor(g, method = "moran", return_gobject = FALSE))
    g1 <- spatialAutoCor(g, method = "geary")
    g2 <- spatialAutoCor(g, param = spatAutoCorParam("geary"))
    expect_equal(getFeatureMetadata(g2, output = "data.table"),
        getFeatureMetadata(g1, output = "data.table"))
    expect_message(
        spatialAutoCor(g, method = "geary", param = spatAutoCorParam("moran"),
            return_gobject = FALSE),
        "ignoring `method`")
    expect_error(spatialAutoCor(g, param = pcaParam("irlba")),
        "must be a spatAutoCorParam")
})

test_that("spatialAutoCor records its step and guards the param route", {
    skip_if_not_installed("GiottoData")
    g <- suppressMessages(suppressWarnings(
        GiottoData::loadGiottoMini("visium", verbose = FALSE)))
    g2 <- spatialAutoCor(g, method = "moran")
    expect_match(tail(names(g2@parameters), 1L), "_spatial_autocor$")
    h <- g2@parameters[[length(g2@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "moranParam")
    expect_error(analyzeData(g, spatAutoCorParam("moran"),
        return_gobject = TRUE), "use spatialAutoCor")
    # a family member without a giotto method stops with a clear message
    setClass("noGiottoSacParam", contains = "spatAutoCorParam",
        where = globalenv())
    on.exit(removeClass("noGiottoSacParam", where = globalenv()), add = TRUE)
    expect_error(spatialAutoCor(g, param = new("noGiottoSacParam")),
        "has no analyzeData\\(\\) method for a giotto object")
})
