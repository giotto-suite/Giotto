#' @include clustering.R
NULL

# hmrfParam ####
#
# HMRF spatial domains as a `clusterData()` verb (adr/0008), the sibling of
# `deconvParam` in deconv-param.R. The algorithm is not in this package: it is
# the spatialHMRF package (github: drieslab/spatialHMRF), which Giotto
# suggests, the way deconvolution uses spatialDWLS. Giotto owns the param
# class, the verb and the gobject plumbing in runHMRF() and
# findSpatialDomains(); the `clusterData` method below is the only code here
# that calls the engine.

#' @title HMRF clustering parameters
#' @name hmrfParam
#' @description
#' Parameters for [clusterData()] that fit the hidden Markov random field
#' (HMRF) model of Zhu et al. (2018), as in the \pkg{smfishHmrf} package:
#' each cell's z-scored expression of spatial genes follows
#' a multivariate Gaussian per domain, and a Potts prior of strength `beta`
#' favours domains shared with spatial neighbours. Fitted by EM with
#' iterated conditional modes over the colour classes of the spatial network,
#' from a k-means start.
#'
#' The model is fitted by the \pkg{spatialHMRF} package, a reimplementation
#' of \pkg{smfishHmrf}. **If you use it, please cite the original paper**
#' (see References).
#' @param k integer, number of domains
#' @param beta numeric, strength of the spatial prior (0: no prior)
#' @param zscore `NULL` (default): chosen from the input when it is read from a
#'   giotto object (see [runHMRF()]), and `"cell"` on a plain matrix;
#'   `"cell"` (as \pkg{smfishHmrf} in Giotto): z-score each cell
#'   across the features after the input values; `"feature"`: z-score each
#'   feature across the cells, for a few features on different scales such
#'   as module scores (needs \pkg{spatialHMRF} >= 0.1.1); `"none"`: use the
#'   values as given
#' @param nstart integer, k-means starts (\pkg{smfishHmrf}: 1000)
#' @param seed integer, seed of the k-means start
#' @param subsample integer: with more cells, the k-means restarts run on
#'   this many random cells and one k-means on all cells refines the best
#'   centres; `Inf` runs them on all cells, as \pkg{smfishHmrf}
#' @param maxit integer, maximum EM iterations
#' @param err numeric, relative change of means and covariances at which EM
#'   stops
#' @param label_tol numeric, share of cells changing domain at which EM
#'   stops; 0 stops on `err` or `maxit` only, as \pkg{smfishHmrf}
#' @param n_icm integer, ICM sweeps per EM iteration
#' @param damp_tolerance,damp_factor a domain's covariance whose determinant
#'   is below `damp_tolerance` gets the smallest diagonal term (searched in
#'   steps of `damp_factor` from 1e-4) that brings it above, as in
#'   \pkg{smfishHmrf}
#' @returns An `hmrfParam` object.
#' @references Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of
#'   spatially associated subpopulations by combining scRNAseq and sequential
#'   fluorescence in situ hybridization data. *Nature Biotechnology* 36,
#'   1183–1190 (2018). \doi{10.1038/nbt.4260}
#' @seealso [runHMRF()]
#' @examples
#' p <- hmrfParam(k = 5, beta = 2)
#' @md
#' @export
hmrfParam <- function(k = 10L, beta = 2, zscore = NULL,
    nstart = 200L, seed = 100L, subsample = 20000L, maxit = 50L, err = 1e-7,
    label_tol = 1e-4, n_icm = 10L, damp_tolerance = 1e-5,
    damp_factor = 1.05) {
    checkmate::assert_int(k, lower = 2)
    checkmate::assert_number(beta, lower = 0)
    if (!is.null(zscore)) {
        zscore <- match.arg(zscore, c("cell", "feature", "none"))
    }
    checkmate::assert_count(nstart, positive = TRUE)
    checkmate::assert_count(seed)
    checkmate::assert_count(maxit, positive = TRUE)
    checkmate::assert_number(subsample, lower = k)
    checkmate::assert_number(err, lower = 0)
    checkmate::assert_number(label_tol, lower = 0, upper = 1)
    checkmate::assert_count(n_icm, positive = TRUE)
    new("hmrfParam", param = list(k = as.integer(k), beta = beta,
        zscore = zscore, nstart = as.integer(nstart), seed = as.integer(seed),
        subsample = subsample, maxit = as.integer(maxit), err = err,
        label_tol = label_tol, n_icm = as.integer(n_icm),
        damp_tolerance = damp_tolerance, damp_factor = damp_factor))
}

#' @rdname hmrfParam
#' @exportClass hmrfParam
setClass("hmrfParam", contains = "BlusterParam", slots = list(param = "list"))

# the paper, shown once per session and listed by objCitations()
setMethod("methodCitation", signature("hmrfParam"), function(x, ...) {
    utils::bibentry("Article",
        author = c("Qian Zhu", "Sheel Shah", "Ruben Dries", "Long Cai",
            "Guo-Cheng Yuan"),
        title = paste("Identification of spatially associated subpopulations",
            "by combining scRNAseq and sequential fluorescence in situ",
            "hybridization data"),
        journal = "Nature Biotechnology", year = 2018, volume = 36,
        pages = "1183--1190", doi = "10.1038/nbt.4260"
    )
})

#' @rdname hmrfParam
#' @param x cells x features values (`matrix` or `Matrix`), cell IDs as row
#'   names (the orientation of the other `clusterData()` methods)
#' @param param an `hmrfParam`
#' @param ... unused
#' @param network spatial network: a `data.frame` with columns `from` and `to`
#'   (cell IDs), each pair listed once
#' @param blocks optional list of integer vectors (positions in
#'   `rownames(x)`) that partition the cells into independent sets of the
#'   network; a DSatur colouring of the network when `NULL`
#' @param init optional list with `mu` (features x k), `sigma`
#'   (features x features x k) and `damp` (length k), e.g. to reuse one start
#'   for several `beta`
#' @details The computation is done by the \pkg{spatialHMRF} package
#'   (`spatialHMRF::hmrf()`), which is suggested rather than imported:
#'   install it with `remotes::install_github("drieslab/spatialHMRF")`.
#'   `clusterData(x, param, network = )` returns a `data.table` with
#'   `cell_ID` and `cluster` (integer). Its attributes: `prob` (cells x k
#'   posterior probabilities), `mu`, `sigma`, `likelihood`, `iterations`,
#'   `init` and `blocks`.
#' @export
setMethod("clusterData", signature("allMatrix", "hmrfParam"),
    function(x, param, ..., network, blocks = NULL, init = NULL) {
        .hmrf_engine_check()
        p <- param@param
        p$zscore <- p$zscore %null% "cell"
        if (identical(p$zscore, "feature") &&
            utils::packageVersion("spatialHMRF") < "0.1.1") {
            stop("[hmrfParam] zscore = \"feature\" needs spatialHMRF >= 0.1.1: ",
                "remotes::install_github(\"drieslab/spatialHMRF\")",
                call. = FALSE)
        }
        fit <- spatialHMRF::hmrf(as.matrix(x), network, k = p$k,
            beta = p$beta, zscore = p$zscore, init = init, blocks = blocks,
            nstart = p$nstart, seed = p$seed, subsample = p$subsample,
            maxit = p$maxit, err = p$err, label_tol = p$label_tol,
            n_icm = p$n_icm, damp_tolerance = p$damp_tolerance,
            damp_factor = p$damp_factor)
        res <- data.table::data.table(cell_ID = rownames(x),
            cluster = fit$class)
        for (a in c("prob", "mu", "sigma", "likelihood", "iterations",
            "init", "blocks")) {
            attr(res, a) <- fit[[a]]
        }
        res
    }
)

# The engine is suggested, not imported: stop with the install line when it
# is missing.
#' @keywords internal
#' @noRd
.hmrf_engine_check <- function() {
    package_check(
        pkg_name = "spatialHMRF",
        repository = "github:drieslab/spatialHMRF"
    )
}


# NULL: "none" on a dimension reduction (factors as given), "feature" on a
# spatial enrichment (few values per cell on different scales), "cell" on
# expression
# HMRF fits a full covariance per domain: the time of a fit grows with the
# square of the number of features
.hmrf_warn_many <- function(n, max_feats = 200L) {
    if (n <= max_feats) return(invisible())
    warning(wrap_txt(sprintf(paste(
        "[runHMRF] fitting %d features directly can take a long time (it",
        "grows with the square of the number of features). Spatial genes",
        "reduced with runNMF() or runPCA() and given as",
        "`dim_reduction_to_use` are faster and usually give better",
        "domains."), n)), call. = FALSE)
}

.hmrf_zscore <- function(zscore, spat_enr_name = NULL,
    dim_reduction_to_use = NULL) {
    zscore <- zscore %null% if (identical(dim_reduction_to_use, "pca")) {
        "feature"
    } else if (!is.null(dim_reduction_to_use)) {
        "none"
    } else if (!is.null(spat_enr_name)) {
        "feature"
    } else {
        "cell"
    }
    match.arg(zscore, c("cell", "feature", "none"))
}


# Which input HMRF reads: an enrichment (`spat_enr_name`), genes
# (`feats_to_use`) or a dimension reduction, by default the stored "pca".
# Genes and enrichments are only used when asked for; two inputs given at
# once stop.
.hmrf_input <- function(dim_reduction_to_use, spat_enr_name, feats_to_use,
    fn = "runHMRF") {
    given <- c(dim_reduction_to_use = !is.null(dim_reduction_to_use),
        spat_enr_name = !is.null(spat_enr_name),
        feats_to_use = !is.null(feats_to_use))
    if (sum(given) > 1L) {
        stop(sprintf("[%s] give one input: %s", fn,
            paste0("`", names(given)[given], "`", collapse = " or ")),
            call. = FALSE)
    }
    if (!any(given)) dim_reduction_to_use <- "pca"
    dim_reduction_to_use
}

# the steps that make HMRF's usual input, for when it is missing
.hmrf_no_input <- function(fn, why = NULL) {
    stop(wrap_txt(paste0("[", fn, "] ", if (length(why)) paste0(why, ". "),
        paste(
        "HMRF uses a dimension reduction of spatially variable genes,",
        "made beforehand (the stored PCA by default):",
        "1. spatialAutoCor(g, method = \"binspect\", return_gobject =",
        "FALSE) for the genes; 2. runNMF() or runPCA() on its top genes;",
        "3. give dim_reduction_to_use = \"nmf\" and dim_reduction_name =",
        "<its name>. Or give `spat_enr_name` or `feats_to_use`."))),
        call. = FALSE)
}

# HMRF's input from a giotto object: a cells x dimensions matrix (a stored
# reduction, a spatial enrichment, or the expression of `feats_to_use`) and
# the spatial network. Shared by runHMRF() and clusterData(<giotto>, hmrfParam).
.hmrf_inputs <- function(gobject, spat_unit, feat_type, expression_values,
    feats_to_use, dim_reduction_to_use, dim_reduction_name,
    dimensions_to_use, spat_enr_name, spatial_network_name,
    fn = "runHMRF") {
    if (!is.null(dim_reduction_to_use)) {
        x <- tryCatch(getDimReduction(gobject, spat_unit = spat_unit,
            feat_type = feat_type, reduction_method = dim_reduction_to_use,
            name = dim_reduction_name %null% dim_reduction_to_use,
            output = "matrix"), error = function(e) {
                .hmrf_no_input(fn, conditionMessage(e))
            })
        if (!is.null(dimensions_to_use)) {
            x <- x[, dimensions_to_use, drop = FALSE]
        }
    } else if (is.null(spat_enr_name)) {
        ex <- getExpression(gobject, spat_unit = spat_unit,
            feat_type = feat_type, values = expression_values,
            output = "exprObj")
        feats <- .npca_feats(gobject, feats_to_use, spat_unit, feat_type)
        .hmrf_warn_many(length(feats %null% rownames(ex[])))
        x <- t(as.matrix(.read_expr_matrix(ex[], feats)))
    } else {
        enr <- getSpatialEnrichment(gobject, spat_unit = spat_unit,
            feat_type = feat_type, name = spat_enr_name,
            output = "data.table")
        cols <- setdiff(names(enr)[vapply(enr, is.numeric, logical(1L))],
            "cell_ID")
        x <- as.matrix(enr[, cols, with = FALSE])
        rownames(x) <- enr$cell_ID
    }
    net <- getSpatialNetwork(gobject, spat_unit = spat_unit,
        name = spatial_network_name, output = "networkDT")
    list(x = x, net = net)
}

#' @rdname hmrfParam
#' @param spat_unit,feat_type spatial unit and feature type (giotto method)
#' @param expression_values,feats_to_use expression input (giotto method)
#' @param dim_reduction_to_use,dim_reduction_name,dimensions_to_use a stored
#'   dimension reduction as input (giotto method)
#' @param spat_enr_name a stored spatial enrichment as input (giotto method)
#' @param spatial_network_name spatial network to use (giotto method)
#' @details On a `giotto` object, `clusterData()` reads one input (a
#'   reduction, an enrichment or features) and the spatial network, fits the
#'   Param as given (including its `zscore`) and returns the table of
#'   `cell_ID` and `cluster`. [findSpatialDomains()] uses it for
#'   `param = hmrfParam(...)`.
#' @export
setMethod("clusterData", signature("giotto", "hmrfParam"),
    function(x, param, spat_unit = NULL, feat_type = NULL,
    expression_values = "scaled", feats_to_use = NULL,
    dim_reduction_to_use = NULL, dim_reduction_name = NULL,
    dimensions_to_use = NULL, spat_enr_name = NULL,
    spatial_network_name = NULL, ...) {
        dim_reduction_to_use <- .hmrf_input(dim_reduction_to_use,
            spat_enr_name, feats_to_use, fn = "clusterData")
        if (is.null(param@param$zscore)) {
            param@param$zscore <- .hmrf_zscore(NULL, spat_enr_name,
                dim_reduction_to_use)
        }
        .hmrf_engine_check()
        spat_unit <- set_default_spat_unit(gobject = x, spat_unit = spat_unit)
        feat_type <- set_default_feat_type(gobject = x,
            spat_unit = spat_unit, feat_type = feat_type)
        inp <- .hmrf_inputs(x, spat_unit = spat_unit, feat_type = feat_type,
            expression_values = expression_values,
            feats_to_use = feats_to_use,
            dim_reduction_to_use = dim_reduction_to_use,
            dim_reduction_name = dim_reduction_name,
            dimensions_to_use = dimensions_to_use,
            spat_enr_name = spat_enr_name,
            spatial_network_name = spatial_network_name, fn = "clusterData")
        clusterData(inp$x, param, network = inp$net)
    }
)

# findSpatialDomains(param = ): the Param's own clusterData() method on the
# giotto object reads its input and returns `cell_ID` and `cluster`; this
# writes the labels. findSpatialDomains() records the history itself, so
# match.call() sees its call.
.spatial_domains_param <- function(gobject, param, ignored, spat_unit,
    feat_type, feats_to_use, dim_reduction_to_use, dim_reduction_name,
    spat_enr_name, name, ...) {
    if (!methods::is(param, "BlusterParam")) {
        stop("[findSpatialDomains] `param` must be a clustering Param ",
            "(a bluster::BlusterParam), such as hmrfParam()", call. = FALSE)
    }
    # a Param from another package needs its own giotto method; bluster's own
    # methods use Giotto's general one
    m <- methods::selectMethod("clusterData", c("giotto", class(param)[[1L]]),
        optional = TRUE)
    general <- is.null(m) || identical(m@defined[["param"]], "BlusterParam")
    if (general && !identical(attr(class(param), "package"), "bluster")) {
        stop("[findSpatialDomains] ", class(param)[[1L]], " has no ",
            "clusterData() method for a giotto object; run its own wrapper ",
            "(for example run<Tool>()).", call. = FALSE)
    }
    # graph clustering runs on a nearest-neighbour network, not on an input
    if (methods::is(param, "NNClusParam")) {
        stop("[findSpatialDomains] ", class(param)[[1L]], " clusters a ",
            "nearest-neighbour network: use method = \"banksy\", or ",
            "createNearestNetwork() and doLeidenCluster().", call. = FALSE)
    }
    if (length(ignored)) {
        message("[findSpatialDomains] `param` is given; ignoring ",
            paste0("`", ignored, "`", collapse = ", "), ".")
    }
    args <- list(spat_unit = spat_unit, feat_type = feat_type,
        feats_to_use = feats_to_use,
        dim_reduction_to_use = dim_reduction_to_use,
        dim_reduction_name = dim_reduction_name %null% dim_reduction_to_use,
        spat_enr_name = spat_enr_name)
    args <- args[!vapply(args, is.null, logical(1L))]
    # Giotto's general bluster method picks its input with `what` and
    # returns the table with `output`; other methods ignore both
    args$what <- if (!is.null(dim_reduction_to_use)) {
        "dimension_reduction"
    } else if (!is.null(spat_enr_name)) "spatial_enrichment" else "expression"
    args$output <- "data.table"
    dots <- list(...)
    if (general) {
        # Giotto's general bluster method takes the subset as `feat_subset`:
        # features of the expression, or dimensions of a reduction (all of
        # them, as HMRF uses, rather than its default of the first 10)
        args$feats_to_use <- NULL
        sub <- if (args$what == "expression") {
            .npca_feats(gobject, feats_to_use, spat_unit, feat_type)
        } else {
            dots$dimensions_to_use
        }
        args["feat_subset"] <- list(sub)
        dots$dimensions_to_use <- NULL
    }
    res <- do.call(clusterData, c(list(gobject, param), args, dots))
    new_meta <- data.table::data.table(cell_ID = res$cell_ID)
    new_meta[[name]] <- res$cluster
    addCellMetadata(gobject, spat_unit = spat_unit,
        feat_type = feat_type, new_metadata = new_meta, by_column = TRUE,
        column_cell_ID = "cell_ID")
}

# runHMRF ####

#' @title Spatial domains with HMRF
#' @name runHMRF
#' @description
#' Finds spatial domains with the hidden Markov random field model of Zhu et
#' al. (2018) (see [hmrfParam()]) for one or more `k` and `beta`, so a range
#' of settings is fitted in one call. For each setting the domains are added
#' to the cell metadata (column `<name>_k<k>_b<beta>`) and the posterior
#' domain probabilities stored as a
#' spatial enrichment of the same name. All `beta` share one k-means start.
#'
#' The input is expression of the features in `feats_to_use`, a stored
#' dimension reduction (`dim_reduction_to_use`), or a stored spatial
#' enrichment (`spat_enr_name`). A few spatially informed values per cell
#' make a fast and stable start, for example NMF factors or PCs of spatial
#' genes ([spatialAutoCor()], then [runNMF()] or [runPCA()] on its top
#' genes) or the module scores of [spatialCoexpression()].
#' Fitting many features directly is slow: the time grows with the square of
#' the number of features, and above 200 a warning says so. These are separate steps, so any gene
#' test, reduction or module method can feed HMRF. **If you use it, please
#' cite the original paper** (see References).
#' @param gobject giotto object
#' @param spat_unit,feat_type spatial unit and feature type
#' @param expression_values expression values (default `"scaled"`)
#' @param feats_to_use genes to fit instead of a dimension reduction: a
#'   character vector (e.g. spatial genes from [binSpect()]) or the name of a
#'   logical feature metadata column such as `"hvf"`. Give one input:
#'   `dim_reduction_to_use`, `spat_enr_name` or `feats_to_use`.
#' @param dim_reduction_to_use reduction method of a stored dimension
#'   reduction to fit (e.g. `"nmf"`); `NULL` uses the stored `"pca"` when no
#'   other input is given
#' @param dim_reduction_name its name; `NULL` uses `dim_reduction_to_use`
#' @param dimensions_to_use its dimensions; `NULL` uses all
#' @param spat_enr_name name of a spatial enrichment to use instead of
#'   expression, e.g. the module scores of [spatialCoexpression()]
#' @param spatial_network_name spatial network
#' @param k integer vector of numbers of domains
#' @param zscore see [hmrfParam()]; `NULL` (default) uses `"feature"` with
#'   PCs (the first PCs would otherwise dominate), `"none"` with another
#'   dimension reduction such as NMF, `"feature"` with `spat_enr_name` and
#'   `"cell"` with expression.
#' @param nstart,seed,subsample,maxit,err,label_tol,n_icm see
#'   [hmrfParam()]
#' @param betas numeric vector of `beta` values
#' @param name prefix of the results
#' @param verbose be verbose
#' @returns The giotto object with the domains and probabilities. The
#'   spatial enrichment of each setting keeps its diagnostics in `misc`
#'   (see [hmrfSummary()]).
#' @details Choosing `k` and `beta`: fit a grid, compare the settings with
#'   [hmrfSummary()], then look at the domains with `spatPlot2D(cell_color =
#'   "<name>_k<k>_b<beta>")` and at the probabilities with
#'   `spatCellPlot2D(spat_enr_names = "<name>_k<k>_b<beta>",
#'   cell_annotation_values = paste0("domain_", 1:k))`.
#' @references Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of
#'   spatially associated subpopulations by combining scRNAseq and sequential
#'   fluorescence in situ hybridization data. *Nature Biotechnology* 36,
#'   1183–1190 (2018). \doi{10.1038/nbt.4260}
#' @seealso [hmrfParam()], [hmrfSummary()]
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' # 1. spatially variable genes
#' sv <- spatialAutoCor(g, method = "binspect", return_gobject = FALSE)
#' svg <- head(sv$feats, 1000)
#'
#' # 2. a dimension reduction of those genes
#' g <- runNMF(g, feats_to_use = svg, k = 10, name = "nmf_svg",
#'     verbose = FALSE)
#'
#' # 3. HMRF on that reduction, for a grid of k and beta
#' g <- runHMRF(g, dim_reduction_to_use = "nmf", dim_reduction_name = "nmf_svg",
#'     k = 5, betas = c(2, 5), nstart = 20, name = "hmrf_nmf")
#' hmrfSummary(g, name = "hmrf_nmf")
#'
#' # or PCs of the same genes (fitted feature-scaled)
#' g <- runPCA(g, feats_to_use = svg, ncp = 20, name = "pca_svg",
#'     verbose = FALSE)
#' g <- runHMRF(g, dim_reduction_to_use = "pca", dim_reduction_name = "pca_svg",
#'     k = 5, betas = 2, nstart = 20, name = "hmrf_pca")
#'
#' # on spatial co-expression module scores
#' sv <- spatialAutoCor(g, method = "moran", return_gobject = FALSE)
#' g <- spatialCoexpression(g, feats = head(sv$feats, 200), n_modules = 8)
#' g <- runHMRF(g, spat_enr_name = "spatial_module", k = 5, nstart = 20,
#'     name = "hmrf_modules")
#' @md
#' @export
runHMRF <- function(gobject, spat_unit = NULL, feat_type = NULL,
    expression_values = "scaled", feats_to_use = NULL,
    dim_reduction_to_use = NULL, dim_reduction_name = NULL,
    dimensions_to_use = NULL, spat_enr_name = NULL,
    spatial_network_name = "Delaunay_network", k = 10L, betas = 2,
    zscore = NULL, nstart = 200L, seed = 100L,
    subsample = 20000L, maxit = 50L, err = 1e-7, label_tol = 1e-4,
    n_icm = 10L, name = "hmrf", verbose = NULL) {
    cell_ID <- NULL # NSE
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_numeric(betas, lower = 0, min.len = 1L)
    checkmate::assert_integerish(k, lower = 2, min.len = 1L)
    checkmate::assert_string(spat_enr_name, null.ok = TRUE)
    checkmate::assert_string(dim_reduction_to_use, null.ok = TRUE)
    dim_reduction_to_use <- .hmrf_input(dim_reduction_to_use, spat_enr_name,
        feats_to_use, fn = "runHMRF")
    # before the input is read, which can be large and dense
    .hmrf_engine_check()
    zscore <- .hmrf_zscore(zscore, spat_enr_name, dim_reduction_to_use)
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject = gobject,
        spat_unit = spat_unit, feat_type = feat_type)

    inp <- .hmrf_inputs(gobject, spat_unit = spat_unit,
        feat_type = feat_type, expression_values = expression_values,
        feats_to_use = feats_to_use,
        dim_reduction_to_use = dim_reduction_to_use,
        dim_reduction_name = dim_reduction_name,
        dimensions_to_use = dimensions_to_use, spat_enr_name = spat_enr_name,
        spatial_network_name = spatial_network_name)
    x <- inp$x
    net <- inp$net

    blocks <- NULL
    for (kk in k) {
        init <- NULL
        for (b in betas) {
            param <- hmrfParam(k = kk, beta = b, zscore = zscore,
                nstart = nstart, seed = seed, subsample = subsample,
                maxit = maxit, err = err, label_tol = label_tol,
                n_icm = n_icm)
            vmsg(.v = verbose, sprintf("runHMRF: k = %d, beta = %g", kk, b))
            res <- clusterData(x, param, network = net, blocks = blocks,
                init = init)
            init <- attr(res, "init")
            blocks <- attr(res, "blocks")
            key <- sprintf("%s_k%d_b%s", name, kk, format(b))

            new_meta <- data.table::data.table(cell_ID = res$cell_ID)
            new_meta[[key]] <- res$cluster
            gobject <- addCellMetadata(gobject, spat_unit = spat_unit,
                feat_type = feat_type, new_metadata = new_meta,
                by_column = TRUE, column_cell_ID = "cell_ID")
            pr <- attr(res, "prob")
            prob <- data.table::as.data.table(pr)
            data.table::setnames(prob, paste0("domain_", seq_len(kk)))
            prob[, cell_ID := res$cell_ID]
            cl <- stats::setNames(res$cluster, res$cell_ID)
            enr <- createSpatEnrObj(prob, name = key, spat_unit = spat_unit,
                feat_type = feat_type, method = "HMRF",
                misc = list(k = kk, beta = b,
                    likelihood = attr(res, "likelihood"),
                    iterations = attr(res, "iterations"),
                    confidence = mean(apply(pr, 1L, max)),
                    coherence = mean(cl[as.character(net$from)] ==
                        cl[as.character(net$to)], na.rm = TRUE),
                    smallest_domain = min(tabulate(res$cluster, kk)) /
                        length(cl)),
                verbose = FALSE)
            gobject <- setSpatialEnrichment(gobject, x = enr,
                spat_unit = spat_unit, feat_type = feat_type, name = key,
                verbose = FALSE)
            gobject <- update_giotto_params(gobject,
                description = sprintf("_hmrf_k%d_b%s", kk, format(b)),
                attachments = list(param = param))
        }
    }
    gobject
}


# hmrfSummary ####

#' @title Compare HMRF settings
#' @name hmrfSummary
#' @description One row per [runHMRF()] setting, to choose `k` and `beta`:
#' * `loglik`: log-likelihood (grows with `k` and `beta`; compare within a
#'   `k`);
#' * `confidence`: mean of each cell's highest posterior probability;
#' * `coherence`: share of spatial network edges whose two cells are in the
#'   same domain (higher `beta` gives smoother domains);
#' * `smallest_domain`: share of cells in the smallest domain (near 0 means
#'   `k` is too large);
#' * `iterations` of EM.
#' @param gobject giotto object
#' @param spat_unit,feat_type spatial unit and feature type
#' @param name prefix used in [runHMRF()]
#' @returns A `data.table`, one row per setting.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' g <- runHMRF(g, feats_to_use = "hvf", k = c(4, 6), betas = c(0, 2, 5),
#'     nstart = 20)
#' hmrfSummary(g)
#' @md
#' @export
hmrfSummary <- function(gobject, spat_unit = NULL, feat_type = NULL,
    name = "hmrf") {
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject = gobject,
        spat_unit = spat_unit, feat_type = feat_type)
    avail <- list_spatial_enrichments(gobject, spat_unit = spat_unit,
        feat_type = feat_type)
    keys <- grep(paste0("^", name, "_k[0-9]+_b"), avail$name, value = TRUE)
    rows <- lapply(keys, function(key) {
        m <- getSpatialEnrichment(gobject, spat_unit = spat_unit,
            feat_type = feat_type, name = key, output = "spatEnrObj")@misc
        data.table::data.table(setting = key, k = m$k, beta = m$beta,
            loglik = m$likelihood, confidence = m$confidence,
            coherence = m$coherence, smallest_domain = m$smallest_domain,
            iterations = m$iterations)
    })
    res <- data.table::rbindlist(rows)
    if (nrow(res)) data.table::setorderv(res, c("k", "beta"))
    res
}


# findSpatialDomains ####

#' @title Find spatial domains
#' @name findSpatialDomains
#' @description
#' One command for spatial domains, with two native methods:
#' * `"hmrf"` (default): the hidden Markov random field ([runHMRF()], Zhu et
#'   al. 2018);
#' * `"banksy"`: the BANKSY embedding ([runNeighborhoodPCA()], Singhal et al.
#'   2024) at `lambda`, clustered by Leiden on an sNN network of all its PCs,
#'   with the defaults of `GiottoConnect::runBanksy()` so the native and
#'   original BANKSY can be compared directly.
#'
#' HMRF fits the input it is given, made in separate steps beforehand:
#' usually a dimension reduction of spatially variable genes
#' (`dim_reduction_to_use`; see the example), or a spatial enrichment
#' (`spat_enr_name`), or the features in `feats_to_use` directly (slow with
#' many features).
#'
#' BANKSY uses `feats_to_use`, by default the `"hvf"` features, or all
#' features when the feature metadata has no `"hvf"` column (for example a
#' gene panel without [calculateHVF()]).
#'
#' **If you use them, please cite the original papers** (see the pages of
#' [runNeighborhoodPCA()] and [runHMRF()]).
#' @param gobject giotto object
#' @param method `"hmrf"` or `"banksy"`
#' @param spat_unit,feat_type spatial unit and feature type
#' @param feats_to_use features: a character vector or a logical feature
#'   metadata column such as `"hvf"`; `NULL` (default) uses `"hvf"` for
#'   `"banksy"`
#' @param dim_reduction_to_use,dim_reduction_name `"hmrf"`: the stored
#'   dimension reduction to fit, e.g. `"nmf"` and the name given to
#'   [runNMF()]; with no input given, the stored `"pca"`; more arguments of [runHMRF()], e.g. `dimensions_to_use`, go
#'   through `...`
#' @param spat_enr_name `"hmrf"` only: a spatial enrichment to fit instead
#'   of expression, such as the module scores of [spatialCoexpression()]
#' @param k number of domains (`"hmrf"`)
#' @param beta spatial prior strength (`"hmrf"`)
#' @param lambda neighbourhood weight (`"banksy"`)
#' @param resolution Leiden resolution (`"banksy"`)
#' @param k_neighbors neighbours of the sNN network on all PCs
#'   (`"banksy"`)
#' @param seed Leiden seed (`"banksy"`)
#' @param param optional clustering Param of the `BlusterParam` family, from
#'   any package: `hmrfParam()`, `GiottoConnect::bayesspaceParam()`, or a
#'   bluster method from [clusterParam()]. When given, `method`, `k`, `beta`,
#'   `lambda`, `resolution`, `k_neighbors` and `seed` are not used: the Param
#'   holds the settings (for HMRF also `zscore`, default `"cell"`). The input
#'   is `dim_reduction_to_use` / `dim_reduction_name`, `spat_enr_name` or
#'   `feats_to_use`, and `...` goes to the Param's `clusterData()` method.
#' @param name name of the cell metadata column with the domains
#' @param ... passed to [runNeighborhoodPCA()] or [runHMRF()] (named
#'   arguments of [neighborhoodPCAParam()] or [hmrfParam()])
#' @returns The giotto object with the domains in cell metadata `name`.
#' @references Singhal V, Chou N, Lee J, et al. BANKSY unifies cell typing
#'   and tissue domain segmentation for scalable spatial omics data analysis.
#'   *Nature Genetics* 56, 431–441 (2024). \doi{10.1038/s41588-024-01664-3}
#'
#'   Zhu Q, Shah S, Dries R, Cai L, Yuan GC. Identification of spatially
#'   associated subpopulations by combining scRNAseq and sequential
#'   fluorescence in situ hybridization data. *Nature Biotechnology* 36,
#'   1183–1190 (2018). \doi{10.1038/nbt.4260}
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' # 1. spatially variable genes
#' sv <- spatialAutoCor(g, method = "binspect", return_gobject = FALSE)
#'
#' # 2. NMF factors of those genes
#' g <- runNMF(g, feats_to_use = head(sv$feats, 1000), k = 10,
#'     name = "nmf_svg", verbose = FALSE)
#'
#' # 3. domains from those factors
#' g <- findSpatialDomains(g, dim_reduction_to_use = "nmf",
#'     dim_reduction_name = "nmf_svg", k = 5, nstart = 20)
#' table(pDataDT(g)$spatial_domain)
#' @md
#' @export
findSpatialDomains <- function(gobject, method = c("hmrf", "banksy"),
    spat_unit = NULL, feat_type = NULL, feats_to_use = NULL,
    dim_reduction_to_use = NULL, dim_reduction_name = NULL,
    spat_enr_name = NULL, k = 10L,
    beta = 2, lambda = 0.8, resolution = 0.8, k_neighbors = 30L,
    seed = 1234L, param = NULL, name = "spatial_domain", ...) {
    # before match.arg(), which makes `method` count as given
    method_given <- !missing(method)
    method <- match.arg(method)
    spat_unit <- set_default_spat_unit(gobject = gobject, spat_unit = spat_unit)
    feat_type <- set_default_feat_type(gobject = gobject,
        spat_unit = spat_unit, feat_type = feat_type)
    if (!is.null(param)) {
        given <- c(method = method_given, k = !missing(k),
            beta = !missing(beta), lambda = !missing(lambda),
            resolution = !missing(resolution),
            k_neighbors = !missing(k_neighbors), seed = !missing(seed))
        gobject <- .spatial_domains_param(gobject, param,
            ignored = names(given)[given], spat_unit = spat_unit,
            feat_type = feat_type,
            feats_to_use = feats_to_use,
            dim_reduction_to_use = dim_reduction_to_use,
            dim_reduction_name = dim_reduction_name,
            spat_enr_name = spat_enr_name, name = name, ...)
        return(update_giotto_params(gobject, description = "_spatial_domains",
            attachments = list(param = param)))
    }
    # inner wrappers do not record history (nested calls); one entry below
    quiet <- function(code) gwith_options(list(giotto.update_param = FALSE),
        code)
    # `...` reaches the wrapper; its param keeps the arguments it takes
    dots <- list(...)
    # BANKSY: "hvf" by default, all features when there are none
    if (method == "banksy" && is.null(feats_to_use)) {
        fm <- fDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
        if ("hvf" %in% colnames(fm)) {
            feats_to_use <- "hvf"
        } else {
            vmsg(.v = dots$verbose, "No 'hvf' column in the feature",
                "metadata; using all features. Run calculateHVF() to use",
                "highly variable features.")
        }
    }
    param_args <- function(f) dots[intersect(names(dots), names(formals(f)))]
    if (method == "banksy") {
        param <- do.call(neighborhoodPCAParam,
            c(list(lambda = lambda), param_args(neighborhoodPCAParam)))
        gobject <- quiet(runNeighborhoodPCA(gobject, spat_unit = spat_unit,
            feat_type = feat_type, feats_to_use = feats_to_use,
            lambda = lambda, name = name, ...))
        n_pcs <- ncol(getDimReduction(gobject, spat_unit = spat_unit,
            feat_type = feat_type, reduction_method = "neighborhood_pca",
            name = name, output = "matrix"))
        gobject <- quiet(createNearestNetwork(gobject, spat_unit = spat_unit,
            feat_type = feat_type, type = "sNN",
            dim_reduction_to_use = "neighborhood_pca",
            dim_reduction_name = name, dimensions_to_use = seq_len(n_pcs),
            k = k_neighbors, name = name, verbose = FALSE))
        gobject <- quiet(doLeidenCluster(gobject, spat_unit = spat_unit,
            feat_type = feat_type, nn_network_to_use = "sNN",
            network_name = name, name = name, resolution = resolution,
            n_iterations = -1, seed_number = seed))
        return(update_giotto_params(gobject, description = "_spatial_domains",
            attachments = list(param = param)))
    }
    # HMRF fits the input it is given (the stored PCA by default); making a
    # better one is a separate step
    dim_reduction_to_use <- .hmrf_input(dim_reduction_to_use, spat_enr_name,
        feats_to_use, fn = "findSpatialDomains")
    hp <- dots[intersect(names(dots), names(formals(hmrfParam)))]
    hp$zscore <- .hmrf_zscore(hp$zscore, spat_enr_name, dim_reduction_to_use)
    param <- do.call(hmrfParam, c(list(k = k, beta = beta), hp))
    gobject <- quiet(do.call(runHMRF, c(list(gobject, spat_unit = spat_unit,
        feat_type = feat_type, feats_to_use = feats_to_use,
        dim_reduction_to_use = dim_reduction_to_use,
        dim_reduction_name = dim_reduction_name,
        spat_enr_name = spat_enr_name, k = k, betas = beta, name = name,
        zscore = hp$zscore), dots[setdiff(names(dots), "zscore")])))
    key <- sprintf("%s_k%d_b%s", name, k, format(beta))
    meta <- pDataDT(gobject, spat_unit = spat_unit, feat_type = feat_type)
    new_meta <- data.table::data.table(cell_ID = meta$cell_ID,
        domain = meta[[key]])
    data.table::setnames(new_meta, "domain", name)
    gobject <- addCellMetadata(gobject, spat_unit = spat_unit,
        feat_type = feat_type, new_metadata = new_meta, by_column = TRUE,
        column_cell_ID = "cell_ID")
    update_giotto_params(gobject, description = "_spatial_domains",
        attachments = list(param = param))
}
