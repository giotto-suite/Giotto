# Multicellular motif enrichment on a spatial network.
#
# Shape follows GiottoClass ADR 0003 (five verb generics) and Giotto ADR 0001
# (wrappers keep their names, dispatch moves to verbs): `cellProximityMotifs()`
# owns everything gobject-shaped and computes nothing, while the numeric work
# is an `analyzeData()` method keyed on a param class.
#
# The engine is a pluggable backend, not a hard-wired dependency. `motifParam`
# is VIRTUAL and defines the contract; `smotifParam` is one implementation of
# it. A second engine is a new concrete subclass plus its own `analyzeData`
# method, contributable from another package with no change here -- the same
# arrangement `pcaParam` has, where GiottoDisk supplies `gramEigenPcaParam`
# from outside this package. Only the `smotifParam` method below knows that
# smotif exists; the router, the result contract and the plots do not.
#
# The router hands over the network carrier as it is held -- an igraph, or a
# backed store -- so the package that owns a carrier supplies the methods that
# read it, as GiottoDisk does for its edge store.


# classes ####

#' @name motif_param
#' @title Motif enrichment parameters
#' @description
#' Parameter classes for [analyzeData()] motif enrichment. `motifParam` is the
#' VIRTUAL contract; concrete subclasses select an engine. `motifParam()` is
#' the factory.
#'
#' A backend supplies a concrete subclass and an `analyzeData` method on it.
#' The method receives the network carrier, plus the cell type labels named by
#' node ID, and must return the result contract described in
#' [cellProximityMotifs()]. The carrier is what the spatial network holds: an
#' `igraph` whose vertex names are cell IDs, or a backed store, whose methods
#' come from the package that owns its class.
#' @param method engine to use. `"auto"` picks the best available:
#'   \pkg{smotif} when installed.
#' @param size motif size: 2, 3 or 4.
#' @param null null model. `"label"` permutes cell type labels over all cells;
#'   `"stratified"` permutes within strata; `"conditional"` holds the observed
#'   pairwise composition fixed, so a 3- or 4-cell motif that is still enriched
#'   is enriched beyond what its constituent pairs already explain.
#' @param n_perm number of null draws.
#' @param set_seed,seed_number seed control. `set_seed = TRUE` (default):
#'   the permutations use `seed_number`, so a run is reproducible;
#'   `FALSE`: a new seed every run.
#' @param ... further engine settings, passed to the engine when it runs
#'   (smotif: e.g. `cond_temp`, `cond_chains`, `threads`).
#' @returns a `motifParam` subclass object
NULL

#' @rdname motif_param
#' @exportClass motifParam
setClass("motifParam", contains = c("VIRTUAL", "analyzeParam"))

#' @rdname motif_param
#' @exportClass smotifParam
setClass("smotifParam", contains = "motifParam")

#' @rdname motif_param
#' @exportClass autoMotifParam
setClass("autoMotifParam", contains = "motifParam")


# param factory ####

#' @rdname motif_param
#' @export
motifParam <- function(method = "auto",
    size = 3L,
    null = c("label", "stratified", "conditional"),
    n_perm = 1000L,
    set_seed = TRUE,
    seed_number = 1234,
    ...) {
    method <- match.arg(tolower(method), c("auto", "smotif"))
    null <- match.arg(null)
    size <- as.integer(size)
    checkmate::assert_int(size, lower = 2L, upper = 4L)
    checkmate::assert_int(as.integer(n_perm), lower = 1L)

    cls <- switch(method,
        "auto" = "autoMotifParam",
        "smotif" = "smotifParam"
    )
    p <- methods::new(cls, param = list(...))
    p$size <- size
    p$null <- null
    p$n_perm <- as.integer(n_perm)
    p$set_seed <- isTRUE(set_seed)
    p$seed_number <- as.numeric(seed_number)
    p
}


# analyzeData(<ANY>, autoMotifParam) ####

# The "auto" sentinel resolves to a concrete engine from what is installed,
# then dispatches again on the carrier. Keyed on ANY because the choice of
# engine does not depend on the carrier; which method runs it does.
#' @rdname motif_param
setMethod(
    "analyzeData", signature(x = "ANY", param = "autoMotifParam"),
    function(x, param, ...) {
        if (!requireNamespace("smotif", quietly = TRUE)) {
            .gstop(
                "no motif engine is available.",
                "Install smotif:",
                '  package_check("smotif", repository = "r-universe:drieslab/smotif")',
                "or supply another engine as a motifParam subclass.",
                sep = "\n"
            )
        }
        p <- methods::new("smotifParam", param = param@param)
        analyzeData(x, p, ...)
    }
)


# analyzeData(<igraph>, smotifParam) ####

# The only smotif-aware code in this package.
#' @rdname motif_param
setMethod(
    "analyzeData", signature(x = "igraph", param = "smotifParam"),
    function(x, param, cell_type = NULL, strata = NULL, anchored_on = NULL,
    ...) {
        package_check("smotif", repository = "r-universe:drieslab/smotif")
        if (utils::packageVersion("smotif") < "0.3.0") {
            .gstop("smotif >= 0.3.0 is needed;",
                "remotes::install_github(\"drieslab/smotif\")")
        }
        if (is.null(cell_type)) {
            .gstop("cell_type labels are required")
        }
        n <- igraph::vcount(x)
        if (length(cell_type) != n) {
            .gstop("cell_type must have one entry per graph vertex")
        }
        el <- igraph::as_edgelist(x, names = FALSE)
        sg <- smotif::SpatialGraph(
            nodes = data.table::data.table(
                cell_id = as.character(igraph::V(x)$name %null%
                    seq_len(n)),
                x = 0, y = 0,
                cell_type = as.character(cell_type),
                sample_id = "s",
                region_id = if (is.null(strata)) {
                    NA_character_
                } else {
                    as.character(strata)
                }
            ),
            edges = data.table::data.table(
                source = as.character(igraph::V(x)$name %null%
                    seq_len(n))[el[, 1L]],
                target = as.character(igraph::V(x)$name %null%
                    seq_len(n))[el[, 2L]],
                sample_id = "s"
            )
        )
        null <- param$null
        if (!is.null(strata) && null == "label") {
            # strata were given: the labels are permuted within them
            null <- "stratified"
        }
        # engine settings given to motifParam(...) (e.g. cond_temp); the
        # call's own ... wins
        args <- utils::modifyList(.motif_engine_args(param), list(...))
        do.call(smotif::motif_enrichment, c(list(
            sg,
            size = param$size,
            n_perm = param$n_perm,
            seed = .motif_seed(param),
            null = null,
            strata_column = if (is.null(strata)) NULL else "region_id",
            anchored_on = anchored_on
        ), args))
    }
)


# analyzeData(<giotto>, motifParam) ####

# Dispatches on the VIRTUAL class, so it serves every engine.
#' @rdname motif_param
#' @param spat_unit,feat_type spatial unit and feature type
#' @param spatial_network_name name of the spatial network to use
#' @param cluster_column cell metadata column holding cell type labels
#' @param strata_column optional cell metadata column to stratify the null by
#' @param anchored_on optional character vector of cell IDs
#' @param x a `giotto` object, or a network carrier (an `igraph`, or a backed
#'   store)
#' @param cell_type cell type labels, one per node, named by node ID
#'   (carrier methods only)
#' @param strata optional strata, one per node, named by node ID (carrier
#'   methods only)
setMethod(
    "analyzeData", signature(x = "giotto", param = "motifParam"),
    function(x, param,
    spat_unit = NULL, feat_type = NULL,
    spatial_network_name = "Delaunay_network",
    cluster_column = NULL,
    strata_column = NULL,
    anchored_on = NULL,
    ...) {
        spat_unit <- set_default_spat_unit(gobject = x, spat_unit = spat_unit)
        feat_type <- set_default_feat_type(
            gobject = x, spat_unit = spat_unit, feat_type = feat_type
        )
        if (is.null(cluster_column)) {
            .gstop("cluster_column is required")
        }

        meta <- getCellMetadata(x,
            spat_unit = spat_unit, feat_type = feat_type,
            output = "data.table", copy_obj = TRUE
        )
        if (!cluster_column %in% colnames(meta)) {
            .gstop(sprintf(
                "cluster_column '%s' is not a cell metadata column",
                cluster_column
            ))
        }

        net <- getSpatialNetwork(x,
            spat_unit = spat_unit, name = spatial_network_name,
            output = "spatialNetworkObj", verbose = FALSE
        )[]
        vids <- spatIDs(net)
        if (!length(vids)) {
            .gstop(
                "the spatial network has no vertex names, so its nodes",
                "cannot be matched to cell metadata"
            )
        }
        # Named, so a carrier method that reads its nodes in another order
        # can realign by ID rather than trusting position.
        lab <- stats::setNames(.motif_align(meta, vids, cluster_column), vids)
        strata <- NULL
        if (!is.null(strata_column)) {
            if (!strata_column %in% colnames(meta)) {
                .gstop(sprintf(
                    "strata_column '%s' is not a cell metadata column",
                    strata_column
                ))
            }
            strata <- stats::setNames(
                .motif_align(meta, vids, strata_column), vids
            )
        }

        res <- analyzeData(net, param,
            cell_type = lab, strata = strata,
            anchored_on = anchored_on, ...
        )
        .motif_check_contract(res)
        # what the result was computed on, so plots need not be told again
        attr(res, "motif_info") <- list(
            spat_unit = spat_unit, feat_type = feat_type,
            spatial_network_name = spatial_network_name,
            cluster_column = cluster_column, strata_column = strata_column,
            size = param$size, null = param$null, n_perm = param$n_perm
        )
        res
    }
)


# helpers ####

# The seed of a run: `seed_number` with `set_seed = TRUE`, otherwise a fresh
# one from R's random stream, so repeated runs differ.
#' @keywords internal
#' @noRd
.motif_seed <- function(param) {
    if (isTRUE(param$set_seed)) {
        as.integer(param$seed_number)
    } else {
        sample.int(.Machine$integer.max, 1L)
    }
}

# Engine settings given through motifParam(...): everything that is not one
# of the param's own entries.
#' @keywords internal
#' @noRd
.motif_engine_args <- function(param) {
    a <- param@param
    a[setdiff(names(a), c("size", "null", "n_perm", "set_seed", "seed_number"))]
}

#' @keywords internal
#' @noRd
.motif_align <- function(meta, vids, column) {
    v <- meta[[column]]
    names(v) <- meta[["cell_ID"]]
    out <- as.character(v[vids])
    if (anyNA(out)) {
        .gstop(sprintf(
            "%d network node(s) have no '%s' value in cell metadata",
            sum(is.na(out)), column
        ))
    }
    out
}

# `as.igraph()` on the subobject handles the polymorphic `@network` itself: it
# returns the slot when it already holds a graph, and otherwise re-dispatches
# on whatever backend class is there. GiottoDisk registers the method for its
# own stores, which is how a backed network is read without naming that
# package here.
#' @keywords internal
#' @noRd
.motif_network_as_igraph <- function(gobject, spat_unit, name) {
    sn <- getSpatialNetwork(gobject,
        spat_unit = spat_unit, name = name,
        output = "spatialNetworkObj", verbose = FALSE
    )
    igraph::as.igraph(sn)
}

# The contract every engine must satisfy. Checked here rather than trusted, so
# a backend that drifts fails at the boundary instead of inside a plot.
#' @keywords internal
#' @noRd
.motif_check_contract <- function(res) {
    required <- c(
        "motif_id", "topology", "size", "color_tuple", "observed",
        "expected", "sd_null", "z", "fold", "p_enrich", "p_deplete", "p_adj"
    )
    if (!inherits(res, "data.frame")) {
        .gstop("a motif engine must return a data.frame/data.table")
    }
    missing <- setdiff(required, colnames(res))
    if (length(missing)) {
        .gstop(
            "the motif engine's result is missing required column(s):",
            paste(missing, collapse = ", ")
        )
    }
    if (!is.list(res[["color_tuple"]])) {
        .gstop("`color_tuple` must be a list column, one entry per motif")
    }
    invisible(TRUE)
}


# user-facing wrapper ####

#' @title cellProximityMotifs
#' @name cellProximityMotifs
#' @description
#' Enrichment of multicellular motifs -- recurrent arrangements of 2, 3 or 4
#' neighbouring cells -- in a spatial network.
#'
#' Where [cellProximityEnrichment()] asks which *pairs* of cell types sit
#' together more than chance, this asks the same of larger neighbourhoods, and
#' distinguishes their shape: a triangle of three cell types is a different
#' motif from a chain of the same three.
#' @inheritParams data_access_params
#' @param spatial_network_name name of the spatial network to use
#' @param cluster_column cell metadata column holding cell type labels
#' @param size motif size: 2, 3 or 4
#' @param null null model. `"label"` permutes labels over all cells;
#'   `"stratified"` permutes within `strata_column`; `"conditional"` holds the
#'   observed pairwise composition fixed.
#' @param n_perm number of null draws
#' @param strata_column optional cell metadata column to stratify the null by
#' @param anchored_on optional character vector of cell IDs; only motifs
#'   touching one of them are counted
#' @param method motif engine. `"auto"` uses whatever is installed.
#' @param set_seed,seed_number seed control
#' @param ... passed to the engine
#' @returns a `data.table`, one row per motif class, with columns
#'   `motif_id`, `topology`, `size`, `color_tuple` (list column of cell type
#'   labels in canonical orbit order), `observed`, `expected`, `sd_null`, `z`,
#'   `fold`, `p_enrich`, `p_deplete` and `p_adj`.
#' @details
#' Under the default `"label"` null, a 3- or 4-cell motif built out of an
#' attracting pair will look enriched simply because the pair is. Use
#' `null = "conditional"` to ask the higher-order question: it holds the
#' observed pairwise cell-type composition fixed, so what remains is enrichment
#' beyond what the pairs already explain.
#'
#' `topology` names the arrangement: `edge`; `open` (a chain) and `closed` (a
#' triangle) at size 3; and `claw`, `path`, `cycle`, `paw`, `diamond` and `K4`
#' at size 4. Positions in `color_tuple` are structural roles, not sorted, so
#' `A-B-B` and `B-A-A` are different motifs.
#'
#' Requires an engine. \pkg{smotif} is the reference one, and its
#' \pkg{smotifrs} backend is what makes size 4 tractable at scale.
#' @section Building the network for a large section:
#' On a large section the network, not the motif counting, is the slow step --
#' at 170,000 cells the enrichment takes seconds while the default Delaunay
#' construction takes minutes. Two arguments to
#' [GiottoClass::createSpatialNetwork()] matter:
#'
#' ```r
#' g <- createSpatialNetwork(g,
#'     method = "Delaunay",
#'     delaunay_method = "delaunayn_geometry",   # same graph, far faster
#'     maximum_distance_delaunay = <explicit>    # trim gap-spanning edges
#' )
#' ```
#'
#' `"delaunayn_geometry"` returns the *identical* triangulation to the default
#' `"deldir"` -- the same edges, not an approximation -- in 0.94 s against
#' ~363 s at 200,000 points. It needs the \pkg{geometry} package.
#'
#' Set `maximum_distance_delaunay` explicitly rather than leaving it at
#' `"auto"`. A Delaunay triangulation joins cells across empty space, so a
#' section with gaps gets long edges that are not adjacency in any biological
#' sense, and those edges become motifs. `"auto"` does trim them -- it is the
#' boxplot upper whisker -- but it is one global threshold on a section whose
#' density varies, and on a clustered 20,000-cell set it stranded 124 cells with
#' no edges at all. A cell with no edges is not in the network and so is in no
#' motif; `createSpatialNetwork()` now reports how many. Picking the cutoff from
#' a high quantile of the unfiltered edge lengths keeps that trade-off visible.
#'
#' kNN is faster still but is a different neighbourhood definition, not a speed
#' setting: measured against Delaunay on the same points it shares only ~59% of
#' edges, and `k = 6` gives mean degree 7.1 against Delaunay's 5.9, so it is
#' denser than it looks. [GiottoClass::radiusNetworkParam()] is the option
#' closest in spirit to "cells within this distance".
#' @seealso [cellProximityEnrichment()] for the pairwise case,
#'   [motifParam()] for the parameter object.
#' @examples
#' \dontrun{
#' g <- GiottoData::loadGiottoMini("visium")
#' m <- cellProximityMotifs(g, cluster_column = "leiden_clus", size = 3L)
#' head(m)
#' }
#' @export
cellProximityMotifs <- function(gobject,
    spat_unit = NULL,
    feat_type = NULL,
    spatial_network_name = "Delaunay_network",
    cluster_column,
    size = 3L,
    null = c("label", "stratified", "conditional"),
    n_perm = 1000L,
    strata_column = NULL,
    anchored_on = NULL,
    method = "auto",
    set_seed = TRUE,
    seed_number = 1234,
    ...) {
    p <- motifParam(
        method = method, size = size, null = match.arg(null),
        n_perm = n_perm, set_seed = set_seed, seed_number = seed_number
    )
    analyzeData(gobject, p,
        spat_unit = spat_unit,
        feat_type = feat_type,
        spatial_network_name = spatial_network_name,
        cluster_column = cluster_column,
        strata_column = strata_column,
        anchored_on = anchored_on,
        ...
    )
}
