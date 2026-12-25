# The HMRF engine and its smfishHmrf equivalence are tested in spatialHMRF;
# these tests cover Giotto's verb, wrapper and composition.
options(giotto.has_conda = FALSE, giotto.use_conda = FALSE,
    giotto.no_python_warn = TRUE)

sim_tissue <- function(n = 300, seed = 1) {
    set.seed(seed)
    xy <- matrix(runif(2 * n), ncol = 2) * 10
    dom <- 1L + (xy[, 1] > 5)
    y <- matrix(rnorm(n * 6), n) + c(-1.5, 1.5)[dom]
    ids <- paste0("c", seq_len(n))
    rownames(y) <- ids
    knn <- dbscan::kNN(xy, k = 5)$id
    e <- unique(t(apply(cbind(rep(seq_len(n), 5), as.vector(knn)), 1, sort)))
    list(y = y, dom = dom,
        net = data.frame(from = ids[e[, 1]], to = ids[e[, 2]]))
}

test_that("clusterData(hmrfParam) returns one domain per cell", {
    skip_if_not_installed("spatialHMRF")
    s <- sim_tissue()
    res <- clusterData(s$y, hmrfParam(k = 2, beta = 2, nstart = 10,
        zscore = "none"), network = s$net)
    expect_named(res, c("cell_ID", "cluster"))
    expect_equal(res$cell_ID, rownames(s$y))
    expect_equal(dim(attr(res, "prob")), c(nrow(s$y), 2L))
    expect_true(is.list(attr(res, "blocks")))
    expect_gt(aricode::ARI(res$cluster, s$dom), 0.9)
})

test_that("clusterData(hmrfParam) equals spatialHMRF::hmrf()", {
    skip_if_not_installed("spatialHMRF")
    s <- sim_tissue()
    res <- clusterData(s$y, hmrfParam(k = 2, beta = 2, nstart = 10,
        zscore = "none"), network = s$net)
    fit <- spatialHMRF::hmrf(s$y, s$net, k = 2, beta = 2, zscore = "none",
        nstart = 10)
    expect_identical(res$cluster, fit$class)
    expect_equal(attr(res, "prob"), fit$prob)
})

test_that("hmrfParam passes the start and stopping options to spatialHMRF", {
    skip_if_not_installed("spatialHMRF")
    s <- sim_tissue()
    p <- hmrfParam(k = 2, beta = 2, nstart = 5, zscore = "none",
        subsample = 100, label_tol = 0)
    res <- clusterData(s$y, p, network = s$net)
    fit <- spatialHMRF::hmrf(s$y, s$net, k = 2, beta = 2, zscore = "none",
        nstart = 5, subsample = 100, label_tol = 0)
    expect_identical(res$cluster, fit$class)
    expect_error(hmrfParam(k = 4, subsample = 2))
})

test_that("runHMRF stores domains, probabilities and its param", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    g <- runHMRF(g, feats_to_use = "hvf", k = 4, betas = c(0, 2),
        nstart = 5, verbose = FALSE)
    md <- pDataDT(g)
    expect_true(all(c("hmrf_k4_b0", "hmrf_k4_b2") %in% names(md)))
    enr <- getSpatialEnrichment(g, name = "hmrf_k4_b2", output = "data.table")
    expect_equal(nrow(enr), nrow(md))
    h <- g@parameters[[length(g@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "hmrfParam")
})

test_that("runHMRF fits a k x beta grid and hmrfSummary compares it", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    g <- runHMRF(g, feats_to_use = "hvf", k = c(3, 4), betas = c(0, 4),
        nstart = 5, verbose = FALSE)
    s <- hmrfSummary(g)
    expect_equal(nrow(s), 4L)
    expect_equal(s$k, c(3, 3, 4, 4))
    expect_true(all(s$confidence > 0 & s$confidence <= 1))
    expect_gt(s[k == 3 & beta == 4]$coherence, s[k == 3 & beta == 0]$coherence)
})

test_that("runHMRF checks for the engine before reading its input", {
    local_mocked_bindings(.hmrf_engine_check = function() {
        stop("[test] no engine", call. = FALSE)
    })
    expect_error(runHMRF(giotto()), "no engine")
})

test_that("findSpatialDomains passes wrapper arguments through", {
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    g <- createSpatialNetwork(g, method = "kNN", k = 15, name = "knn15",
        verbose = FALSE)
    g <- findSpatialDomains(g, method = "banksy",
        spatial_network_name = "knn15", npcs = 10, name = "dom",
        verbose = FALSE)
    expect_false(anyNA(pDataDT(g)$dom))
    h <- g@parameters[[length(g@parameters)]]
    expect_equal(attr(h, "attachments")$param$npcs, 10L)
})

test_that("runHMRF and findSpatialDomains fit a spatial enrichment", {
    skip_if_not_installed("spatialHMRF", minimum_version = "0.1.1")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    sv <- spatialAutoCor(g, method = "moran", return_gobject = FALSE)
    g <- spatialCoexpression(g, feats = head(sv$feats, 200), n_modules = 8,
        verbose = FALSE)
    g <- runHMRF(g, spat_enr_name = "spatial_module", k = 4, nstart = 5,
        verbose = FALSE)
    expect_false(anyNA(pDataDT(g)$hmrf_k4_b2))
    h <- g@parameters[[length(g@parameters)]]
    expect_equal(attr(h, "attachments")$param@param$zscore, "feature")
    g <- findSpatialDomains(g, method = "hmrf",
        spat_enr_name = "spatial_module", k = 4, nstart = 5, name = "dom")
    expect_equal(sort(unique(pDataDT(g)$dom)), 1:4)
    h <- g@parameters[[length(g@parameters)]]
    expect_equal(attr(h, "attachments")$param@param$zscore, "feature")
    expect_equal(attr(h, "attachments")$param@param$nstart, 5L)
})

test_that("runHMRF and findSpatialDomains fit a dimension reduction", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("RcppML")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    sv <- spatialAutoCor(g, method = "binspect", return_gobject = FALSE)
    g <- runNMF(g, feats_to_use = head(sv$feats, 200), k = 5,
        name = "spatial_nmf", verbose = FALSE)
    g <- runHMRF(g, dim_reduction_to_use = "nmf",
        dim_reduction_name = "spatial_nmf", k = 4, nstart = 5,
        verbose = FALSE)
    expect_false(anyNA(pDataDT(g)$hmrf_k4_b2))
    h <- g@parameters[[length(g@parameters)]]
    expect_equal(attr(h, "attachments")$param@param$zscore, "none")
    g <- findSpatialDomains(g, method = "hmrf", dim_reduction_to_use = "nmf",
        dim_reduction_name = "spatial_nmf", k = 4, nstart = 5,
        dimensions_to_use = 1:3, name = "dom")
    expect_equal(sort(unique(pDataDT(g)$dom)), 1:4)
    h <- g@parameters[[length(g@parameters)]]
    expect_equal(attr(h, "attachments")$param@param$zscore, "none")
    expect_error(runHMRF(g, dim_reduction_to_use = "nmf",
        spat_enr_name = "x"), "give one input")
})

# an object without an "hvf" feature metadata column, like a gene panel
no_hvf_mini <- function() {
    g <- GiottoData::loadGiottoMini("visium")
    g <- createGiottoObject(
        expression = getExpression(g, values = "raw", output = "matrix"),
        spatial_locs = getSpatialLocations(g, output = "data.table"))
    g <- normalizeGiotto(g, verbose = FALSE)
    createSpatialNetwork(g, method = "Delaunay", verbose = FALSE)
}

test_that("HMRF defaults to the stored PCA and asks for it when missing", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    expect_equal(eval(formals(findSpatialDomains)$method)[1], "hmrf")
    g <- no_hvf_mini()
    expect_error(findSpatialDomains(g, k = 3),
        "uses a dimension reduction.*spatialAutoCor.*runNMF\\(\\) or runPCA\\(\\)")
    expect_error(runHMRF(g, k = 3), "uses a dimension reduction")
    expect_error(runHMRF(g, k = 3, dim_reduction_to_use = "pca",
        feats_to_use = "hvf"), "give one input")
})

test_that("HMRF without an input fits the stored PCA, like asking for it", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    g1 <- findSpatialDomains(g, k = 4, nstart = 5, name = "dom")
    g2 <- findSpatialDomains(g, dim_reduction_to_use = "pca", k = 4,
        nstart = 5, name = "dom")
    expect_equal(pDataDT(g1)$dom, pDataDT(g2)$dom)
    # the param route resolves zscore from the input as the method route does
    g3 <- findSpatialDomains(g, param = hmrfParam(k = 4, nstart = 5),
        name = "dom")
    expect_equal(pDataDT(g3)$dom, pDataDT(g1)$dom)
    expect_null(hmrfParam()@param$zscore)
})

test_that("HMRF scales PCs per feature and leaves NMF factors as they are", {
    expect_identical(.hmrf_zscore(NULL, dim_reduction_to_use = "pca"),
        "feature")
    expect_identical(.hmrf_zscore(NULL, dim_reduction_to_use = "nmf"), "none")
    expect_identical(.hmrf_zscore("none", dim_reduction_to_use = "pca"),
        "none")
    expect_identical(.hmrf_zscore(NULL), "cell")
})

test_that("BANKSY falls back to all features without hvf", {
    skip_if_not_installed("GiottoData")
    g <- no_hvf_mini()
    expect_message(
        g <- findSpatialDomains(g, method = "banksy", name = "dom",
            verbose = TRUE),
        "using all features")
    expect_true("dom" %in% names(pDataDT(g)))
})

test_that("runHMRF warns when it fits many features directly", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- no_hvf_mini()
    expect_warning(
        runHMRF(g, feats_to_use = head(featIDs(g), 201), k = 2, betas = 0,
            nstart = 2, maxit = 2, verbose = FALSE),
        "201 features directly can take a long time")
    expect_no_warning(
        runHMRF(g, feats_to_use = head(featIDs(g), 20), k = 2, betas = 0,
            nstart = 2, maxit = 2, verbose = FALSE))
})

test_that("findSpatialDomains names features it cannot find", {
    skip_if_not_installed("GiottoData")
    g <- no_hvf_mini()
    expect_error(findSpatialDomains(g, method = "banksy", feats_to_use = "hvf"),
        "'hvf' not a feature metadata column or a feature.*calculateHVF")
    expect_error(findSpatialDomains(g, method = "banksy",
        feats_to_use = c("Gfap", "notagene")), "'notagene'")
})

test_that("findSpatialDomains(param = ) runs a spatial domain engine", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    # HMRF: the param route equals the method route for the same settings
    g1 <- findSpatialDomains(g, method = "hmrf", dim_reduction_to_use = "pca",
        k = 4, nstart = 5, name = "dom")
    p <- hmrfParam(k = 4, nstart = 5)
    g2 <- findSpatialDomains(g, param = p, dim_reduction_to_use = "pca",
        name = "dom")
    expect_equal(pDataDT(g2)$dom, pDataDT(g1)$dom)
    h <- g2@parameters[[length(g2@parameters)]]
    expect_s4_class(attr(h, "attachments")$param, "hmrfParam")
    expect_match(tail(names(g2@parameters), 1L), "_spatial_domains$")
    # the entry holds findSpatialDomains' own arguments
    expect_true("dim_reduction_to_use" %in% names(h))
    expect_message(findSpatialDomains(g, method = "banksy", k = 3, param = p,
        dim_reduction_to_use = "pca"), "ignoring `method`, `k`")
    # only settings actually given are named; `method` is not, by default
    expect_no_message(findSpatialDomains(g, param = p,
        dim_reduction_to_use = "pca", name = "dom"), message = "ignoring")
    # only the spatial domain family: clustering without the spatial context
    # runs through clusterData()
    expect_error(findSpatialDomains(g, param = pcaParam("irlba")),
        "must be a spatialDomainParam engine")
    expect_error(findSpatialDomains(g,
        param = clusterParam("kmeans", centers = 3)),
        "must be a spatialDomainParam engine")
    # an engine without a giotto method runs through its own wrapper
    setClass("noGiottoDomainParam", contains = "spatialDomainParam",
        where = globalenv())
    on.exit(removeClass("noGiottoDomainParam", where = globalenv()),
        add = TRUE)
    expect_error(findSpatialDomains(g, param = new("noGiottoDomainParam")),
        "has no clusterData\\(\\) method for a giotto object")
})

test_that("HMRF wrappers return the results with return_gobject = FALSE", {
    skip_if_not_installed("spatialHMRF")
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    g1 <- findSpatialDomains(g, dim_reduction_to_use = "pca", k = 4,
        nstart = 5, name = "dom")
    r1 <- findSpatialDomains(g, dim_reduction_to_use = "pca", k = 4,
        nstart = 5, name = "dom", return_gobject = FALSE)
    expect_s3_class(r1, "data.table")
    expect_equal(r1$cluster[match(pDataDT(g1)$cell_ID, r1$cell_ID)],
        pDataDT(g1)$dom)
    r2 <- findSpatialDomains(g, param = hmrfParam(k = 4, nstart = 5),
        dim_reduction_to_use = "pca", return_gobject = FALSE)
    expect_equal(r2$cluster, r1$cluster)
    rh <- runHMRF(g, dim_reduction_to_use = "pca", k = 4, betas = c(0, 2),
        nstart = 5, return_gobject = FALSE, verbose = FALSE)
    expect_named(rh, c("hmrf_k4_b0", "hmrf_k4_b2"))
    expect_true(!is.null(attr(rh[[2]], "prob")))
    # nothing was written to the object
    expect_false("hmrf_k4_b2" %in% names(pDataDT(g)))
})

test_that("findSpatialDomains(param = ) names inputs the engine does not take", {
    skip_if_not_installed("GiottoData")
    g <- GiottoData::loadGiottoMini("visium")
    # an engine whose giotto method reads only a dimension reduction
    setClass("toyDomainParam", contains = "spatialDomainParam",
        where = globalenv())
    setMethod(GiottoGenerics::clusterData, signature("giotto", "toyDomainParam"),
        function(x, param, spat_unit = NULL, feat_type = NULL,
            dim_reduction_to_use = NULL, ...) {
            ids <- spatIDs(x)
            data.table::data.table(cell_ID = ids,
                cluster = rep_len(1:2, length(ids)))
        }, where = globalenv())
    on.exit({
        removeMethod(GiottoGenerics::clusterData, signature("giotto", "toyDomainParam"),
            where = globalenv())
        removeClass("toyDomainParam", where = globalenv())
    }, add = TRUE)
    p <- new("toyDomainParam", param = list())
    expect_message(findSpatialDomains(g, param = p,
        feats_to_use = head(featIDs(g), 5), return_gobject = FALSE),
        "toyDomainParam does not use `feats_to_use`; ignoring it")
    expect_no_message(findSpatialDomains(g, param = p,
        dim_reduction_to_use = "pca", return_gobject = FALSE))
})
