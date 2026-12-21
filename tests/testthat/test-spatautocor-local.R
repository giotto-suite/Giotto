# local spatial autocorrelation: localAutoCorParam, analyzeData(matrix),
# runLocalAutoCor(), and spatialAutoCorLocal() routed through them

.lm_grid <- function() {
    # 6 x 6 grid with a high corner, rook neighbours
    xy <- expand.grid(i = 1:6, j = 1:6)
    cells <- paste0("c", seq_len(nrow(xy)))
    nb <- which(as.matrix(stats::dist(xy)) == 1, arr.ind = TRUE)
    nb <- nb[nb[, 1] < nb[, 2], ]
    net <- data.frame(from = cells[nb[, 1]], to = cells[nb[, 2]],
        weight = runif(nrow(nb), 0.5, 2))
    set.seed(5)
    x <- rbind(
        corner = ifelse(xy$i <= 3 & xy$j <= 3, 5, 0) + rnorm(36, sd = 0.3),
        noise = rnorm(36))
    colnames(x) <- cells
    list(x = x, net = net)
}

.lm_spdep <- function(x, net, weighted, conditional) {
    cells <- colnames(x)
    W <- Matrix::sparseMatrix(i = match(c(net$from, net$to), cells),
        j = match(c(net$to, net$from), cells),
        x = rep(if (weighted) net$weight else 1, 2),
        dims = rep(length(cells), 2))
    lw <- suppressWarnings(spdep::mat2listw(as(W, "CsparseMatrix"),
        style = "W", zero.policy = TRUE))
    lapply(rownames(x), function(f) {
        spdep::localmoran(x[f, ], lw, zero.policy = TRUE,
            conditional = conditional)
    })
}

test_that("local Moran's I and its z-score match spdep::localmoran()", {
    skip_if_not_installed("spdep")
    d <- .lm_grid()
    for (weighted in c(FALSE, TRUE)) for (variance in c("conditional", "total")) {
        res <- analyzeData(d$x, localAutoCorParam("moran", weighted = weighted,
            variance = variance), network = d$net)
        ref <- .lm_spdep(d$x, d$net, weighted, variance == "conditional")
        for (k in seq_len(nrow(d$x))) {
            expect_equal(unname(res$statistic[k, ]), unname(ref[[k]][, "Ii"]),
                tolerance = 1e-10)
            expect_equal(unname(res$z[k, ]), unname(ref[[k]][, "Z.Ii"]),
                tolerance = 1e-10)
        }
        expect_identical(dimnames(res$statistic), dimnames(d$x))
    }
})

test_that("a clustered feature is positive in its cluster; sparse input works", {
    d <- .lm_grid()
    res <- analyzeData(Matrix::Matrix(d$x, sparse = TRUE),
        localAutoCorParam("moran"), network = d$net)
    corner <- d$x["corner", ] > 2.5
    expect_gt(min(res$statistic["corner", corner]), 0)
    expect_gt(stats::median(res$z["corner", corner]), 1.96)
})

test_that("isolated cells and constant features get NA", {
    d <- .lm_grid()
    x <- cbind(d$x, lonely = c(1, 1))
    x <- rbind(x, flat = 2)
    res <- analyzeData(x, localAutoCorParam("moran"), network = d$net)
    expect_true(all(is.na(res$statistic[, "lonely"])))
    expect_true(all(is.na(res$z[, "lonely"])))
    expect_true(all(is.na(res$statistic["flat", ])))
    expect_false(anyNA(res$statistic["corner", colnames(d$x)]))
})

test_that("the param records its papers", {
    expect_length(methodCitation(localAutoCorParam("moran")), 2L)
    expect_length(methodCitation(localAutoCorParam("moran",
        variance = "total")), 1L)
    expect_length(methodCitation(localAutoCorParam("gi")), 2L)
    expect_error(localAutoCorParam("geary"))
    expect_error(localAutoCorParam("gi*", weighted = TRUE), "equal weights")
})

test_that("Getis-Ord Gi and Gi* z-scores match spdep::localG()", {
    skip_if_not_installed("spdep")
    d <- .lm_grid()
    cells <- colnames(d$x)
    for (weighted in c(FALSE, TRUE)) {
        res <- analyzeData(d$x, localAutoCorParam("gi", weighted = weighted),
            network = d$net)
        W <- Matrix::sparseMatrix(i = match(c(d$net$from, d$net$to), cells),
            j = match(c(d$net$to, d$net$from), cells),
            x = rep(if (weighted) d$net$weight else 1, 2),
            dims = rep(length(cells), 2))
        lw <- suppressWarnings(spdep::mat2listw(as(W, "CsparseMatrix"),
            style = "W", zero.policy = TRUE))
        for (k in seq_len(nrow(d$x))) {
            expect_equal(unname(res$z[k, ]),
                as.numeric(spdep::localG(d$x[k, ], lw)), tolerance = 1e-10)
        }
    }
    res <- analyzeData(d$x, localAutoCorParam("gi*"), network = d$net)
    lws <- spdep::nb2listw(spdep::include.self(lw$neighbours), style = "B")
    for (k in seq_len(nrow(d$x))) {
        expect_equal(unname(res$z[k, ]),
            as.numeric(spdep::localG(d$x[k, ], lws)), tolerance = 1e-10)
    }
    corner <- d$x["corner", ] > 2.5
    expect_gt(stats::median(res$z["corner", corner]), 1.96)
})

test_that("runLocalAutoCor() stores both values and spatialAutoCorLocal() routes to it", {
    skip_if_not_installed("GiottoData")
    g <- suppressWarnings(GiottoData::loadGiottoMini("visium", verbose = FALSE))
    feats <- utils::head(fDataDT(g)$feat_ID, 3)
    g2 <- runLocalAutoCor(g, feats = feats,
        spatial_network_name = "Delaunay_network", verbose = FALSE)
    lm <- getExpression(g2, values = "local_moran", output = "matrix")
    expect_identical(rownames(lm), feats)
    expect_identical(colnames(lm), spatIDs(g))
    expect_true("local_moran_z" %in% objManifest(g2, slots = "expression", output = "data.table")$name)

    if (requireNamespace("GiottoConnect", quietly = TRUE)) {
        chk <- GiottoConnect::checkGiottoMethod(g, g2, slots = "expression",
            param_class = "localMoranParam")
        expect_true(all(chk$pass), info = paste(chk$message, collapse = "; "))
    }

    leg <- spatialAutoCorLocal(g, feats = feats, method = "moran",
        spatial_network_to_use = "Delaunay_network", wm_method = "adjacency",
        return_gobject = FALSE, output = "data.table", verbose = FALSE)
    expect_equal(unname(as.matrix(leg[, feats, with = FALSE])),
        unname(t(as.matrix(lm))))

    g3 <- runLocalAutoCor(g, method = "gi*", feats = feats,
        spatial_network_name = "Delaunay_network", verbose = FALSE)
    expect_true(all(c("local_gistar", "local_gistar_z") %in%
        objManifest(g3, slots = "expression", output = "data.table")$name))
    for (m in c("gi", "gi*", "mean")) {
        leg <- spatialAutoCorLocal(g, feats = feats, method = m,
            spatial_network_to_use = "Delaunay_network",
            wm_method = "adjacency", return_gobject = FALSE,
            output = "data.table", verbose = FALSE)
        expect_identical(names(leg), c(feats, "cell_ID"))
        expect_false(anyNA(as.matrix(leg[, feats, with = FALSE])))
    }
})

test_that("features default to those flagged by a stored global Moran's I", {
    skip_if_not_installed("GiottoData")
    g <- suppressWarnings(GiottoData::loadGiottoMini("visium", verbose = FALSE))
    fm <- fDataDT(g)
    flag <- data.table::data.table(feat_ID = fm$feat_ID,
        moran.padj = ifelse(seq_len(nrow(fm)) <= 4, 0.01, 0.5))
    g <- addFeatMetadata(g, new_metadata = flag, by_column = TRUE,
        column_feat_ID = "feat_ID")
    res <- runLocalAutoCor(g, spatial_network_name = "Delaunay_network",
        return_gobject = FALSE, verbose = FALSE)
    expect_identical(rownames(res$statistic), fm$feat_ID[1:4])
})

test_that("localAutoCorClusters() labels cells as spdep's quadrants and hot spots", {
    skip_if_not_installed("spdep")
    d <- .lm_grid()
    cells <- colnames(d$x)
    locs <- data.frame(x_index = rep(1:6, 6), y_index = rep(1:6, each = 6),
        cell_ID = cells)
    g <- suppressWarnings(createGiottoObject(
        expression = list(normalized = d$x), spatial_locs = locs,
        verbose = FALSE))
    g <- createSpatialNetwork(g, method = "kNN", k = 4L,
        maximum_distance_knn = 1, name = "rook", verbose = FALSE)
    net <- as.data.frame(getSpatialNetwork(g, name = "rook",
        output = "networkDT"))
    g <- runLocalAutoCor(g, feats = "corner", spatial_network_name = "rook",
        verbose = FALSE)
    lab <- localAutoCorClusters(g, feats = "corner", alpha = 1,
        return_gobject = FALSE)
    W <- Matrix::sparseMatrix(i = match(c(net$from, net$to), cells),
        j = match(c(net$to, net$from), cells), x = 1,
        dims = rep(length(cells), 2))
    W@x[] <- 1
    lw <- suppressWarnings(spdep::mat2listw(as(W, "CsparseMatrix"),
        style = "W"))
    q <- attr(spdep::localmoran(d$x["corner", ], lw), "quadr")$pysal
    expect_identical(as.character(lab$local_moran_cluster_corner),
        tolower(as.character(q)))

    sig <- localAutoCorClusters(g, feats = "corner", return_gobject = FALSE)
    expect_true(all(levels(sig[[2]]) == c("high-high", "low-low", "high-low",
        "low-high", "not significant")))

    g <- runLocalAutoCor(g, method = "gi*", feats = "corner",
        spatial_network_name = "rook", verbose = FALSE)
    g <- localAutoCorClusters(g, feats = "corner", method = "gi*")
    cm <- pDataDT(g)
    corner <- d$x["corner", cm$cell_ID] > 2.5
    hot <- cm$local_gistar_cluster_corner == "hot spot"
    expect_gt(mean(hot[corner]), 0.5)
    expect_false(any(hot[!corner & cm$local_gistar_cluster_corner != "not significant" &
        d$x["corner", cm$cell_ID] < 1]))
})
