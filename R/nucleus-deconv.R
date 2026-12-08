# nucleus deconvolution ####
#
# Types every cell of a segmentation (e.g. H&E nuclei) from the spots it lies
# in: a classifier on per-cell features (e.g. image embeddings stored as
# expression of the cell spatial unit) is trained so that the mean prediction
# of each spot's cells explains the spot's expression through spatialDWLS's
# dampened WLS, starting from the spot's deconvolved proportions. The pieces
# are the bag model (bag-model.R) and spatialDWLS::dwls_design(); this file is
# the gobject plumbing.


#' @title Type cells from the spots they lie in
#' @name runNucleusDeconv
#' @description
#' Predict the cell type of every cell of a segmentation, such as nuclei on
#' an H&E image, from spot-level data: per-cell features, the spots' expression
#' and a cell type signature. A classifier on the features is trained so that
#' the average prediction over the cells in a spot explains the spot's
#' expression the way spatialDWLS fits it (dampened weighted least squares),
#' and stays close to the spot's deconvolved proportions. It then types every
#' cell, also those between spots.
#' @inheritParams signature_analysis_params
#' @inheritParams deconvolution_params
#' @param spat_unit spatial unit (e.g. "cell"). Here the cells to type, e.g.
#'   `"nucleus"`. They need spatial locations (e.g. polygon centroids from
#'   [addSpatialCentroidLocations()]) and their features as an expression
#'   matrix, features by cells.
#' @param feat_type feature type (e.g. "rna", "dna", "protein"). Here the
#'   feature type of the cell features, e.g. `"img"`; `NULL` takes the one
#'   they are stored under.
#' @param expression_values character. Which expression values to use, e.g.
#'   "normalized". A method's own default is shown in its Usage section. Here
#'   the cell features; `NULL` takes the first of `spat_unit` and `feat_type`.
#' @param spot_unit spatial unit of the spots. It needs polygons of the same
#'   name, the expression, the cluster column and the deconvolution.
#' @param spot_feat_type feature type of the spot expression
#' @param spot_values expression values of the spots, log-scaled (base
#'   `logbase`, a training setting, default 2)
#' @param cluster_column character. Cell metadata column holding the cluster
#'   assignment used to group cells. Here the spot clusters of `spot_unit`;
#'   spatialDWLS chooses its dampening constant per cluster.
#' @param deconv_name spatial enrichment of `spot_unit` with the starting cell
#'   type proportions (e.g. from [runDWLSDeconv()], or any method imported
#'   with [createSpatEnrObj()]). Its columns must include the cell types of
#'   `sign_matrix`. `NULL` trains from the expression alone, which can
#'   collapse onto a few cell types on real data.
#' @param dim_reduction_to_use,dim_reduction_name,dimensions_to_use use a
#'   dimension reduction of the cells as their features instead of the
#'   expression, e.g. `"pca"` of HDF5-backed image embeddings: training then
#'   reads a small dense matrix instead of the full embeddings. `NULL` name:
#'   the first reduction of that type for `spat_unit` and `feat_type`;
#'   `NULL` dimensions: all.
#' @param param a `nucleusDeconvParam` from [deconvParam()]`("nucleus", ...)`
#'   with the training settings. `NULL` (default) builds one from `...`.
#' @param ... training settings passed to [deconvParam()]: `loss_weights`
#'   (named `dwls`, `proportion`, `confidence`), `warm`, `learner`,
#'   `epochs`, `lr`, `batch_size`, `weight_decay`, `adam`, `split`,
#'   `min_groups`, `seed`, `chunk_size`; see [deconv_param].
#' @param name character. Name to store the result under in the giotto
#'   object's spatial enrichment slot. `NULL` (default) uses the method's own
#'   name -- see the Usage section. It is also the prefix of the metadata
#'   columns (`"nucleusDeconv"` when `NULL`).
#' @param verbose be verbose
#' @returns
#' With `return_gobject = TRUE`, the giotto object with:
#' * a spatial enrichment `name` on `spat_unit`/`feat_type`: the probability
#'   of each cell type for every cell. Its `misc$model` is the fitted model;
#'   [predict()] applies it to the same features of other cells
#'   ([predict.bagModel()]).
#' * cell metadata columns `<name>_type` (most probable type),
#'   `<name>_confidence` (its probability) and `<name>_spot` (the spot the
#'   cell lies in, `NA` between spots).
#'
#' Otherwise the spatial enrichment object.
#' @details
#' This is a reimplementation of the weakly supervised learner of HEDeST
#' (Gortana et al. 2026): a per-cell classifier whose mean prediction over
#' each spot's cells is fitted to the spot's deconvolved proportions
#' (HEDeST's proportion loss, with its confidence loss as tie-breaker). It
#' differs in adding spatialDWLS's dampened WLS on the spot expression as a
#' loss (Dong and Yuan 2021), in its default learner (a linear softmax in R
#' instead of HEDeST's MLP in PyTorch; on the nucleus-typing benchmark
#' within about one point of accuracy) and in typing cells between spots
#' with the same model, without HEDeST's prior-shift adjustment. Please cite
#' both papers ([GiottoClass::methodCitation()] on the param).
#'
#' Spots are split into training, validation and test spots (`split`); the
#' epoch with the lowest validation loss is kept and its loss on the test
#' spots is reported. Only the cells inside spots are used to train.
#'
#' The losses: `dwls` is [spatialDWLS::dwls_expression_loss()] on the mean
#' prediction of each spot's cells; `proportion` the mean squared difference
#' between that mean and the starting proportions; `confidence` the mean of
#' `-log(max p)` over the cells, which makes each cell choose a type.
#'
#' The cells' features are read `chunk_size` cells at a time; the cells in
#' spots are held in memory as a dense matrix to train. For large
#' disk-backed embeddings, train on a dimension reduction
#' (`dim_reduction_to_use = "pca"`).
#' @references
#' Gortana L, Chadoutaud L, Bourgade R, Barillot E, Walter T (2026). HEDeST:
#' An Integrative Approach to Enhance Spatial Transcriptomic Deconvolution
#' with Histology. bioRxiv. \doi{10.64898/2026.01.06.697922}
#'
#' Dong R, Yuan GC (2021). SpatialDWLS: accurate deconvolution of spatial
#' transcriptomic data. Genome Biology 22, 145.
#' \doi{10.1186/s13059-021-02362-7}
#' @family spatial deconvolution
#' @seealso [calculateImageEmbedding()] for the cell features from an image;
#'   [hierarchicalCellTypes()] to report a lineage and a confident subtype;
#'   [calculateLabelProportions()] for the spot composition from the typed
#'   cells; [analyzeData()] with [deconvParam()]`("nucleus")` for the method
#'   on plain data.
#' @md
#' @export
runNucleusDeconv <- function(gobject,
        spat_unit,
        feat_type = NULL,
        expression_values = NULL,
        dim_reduction_to_use = NULL,
        dim_reduction_name = NULL,
        dimensions_to_use = NULL,
        spot_unit = NULL,
        spot_feat_type = NULL,
        spot_values = "normalized",
        cluster_column = "leiden_clus",
        sign_matrix,
        deconv_name = "DWLS",
        param = NULL,
        name = NULL,
        return_gobject = TRUE,
        verbose = NULL,
        ...) {
    # NSE vars
    cell_ID <- spot <- NULL

    fname <- "[runNucleusDeconv]"
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_character(spat_unit, len = 1L)
    if (is.null(name)) name <- "nucleusDeconv"
    checkmate::assert_character(name, len = 1L)
    if (is.null(param)) param <- deconvParam("nucleus", ...)
    checkmate::assert_class(param, "nucleusDeconvParam")
    w <- param$loss_weights
    if (w[["proportion"]] > 0 && is.null(deconv_name)) {
        w[["proportion"]] <- 0
        param$loss_weights <- w
    }
    if (w[["dwls"]] == 0 && w[["proportion"]] == 0) {
        stop(fname, " no loss on the spots: give `deconv_name` or a ",
            "`dwls` weight.", call. = FALSE)
    }

    # the cells' feature type: the one their features are stored under, not
    # the object's default (which is usually the spots' "rna")
    feat_type <- feat_type %null% .nd_first_expr(gobject, spat_unit)$feat_type
    spot_unit <- set_default_spat_unit(gobject, spat_unit = spot_unit)
    spot_feat_type <- set_default_feat_type(gobject,
        spat_unit = spot_unit, feat_type = spot_feat_type)
    if (identical(spot_unit, spat_unit)) {
        stop(fname, " `spot_unit` and `spat_unit` are the same spatial unit.",
            call. = FALSE)
    }

    # groups: the spot each cell's location falls in
    groups <- .nd_groups(gobject, spot_unit = spot_unit, spat_unit = spat_unit)
    vmsg(.v = verbose, fname, sprintf("%d cells in %d spots",
        data.table::uniqueN(groups$cell_ID), data.table::uniqueN(groups$group)))

    # spot data for the losses
    spot_expr <- cell_clusters <- start_props <- NULL
    if (w[["dwls"]] > 0) {
        cm <- pDataDT(gobject, spat_unit = spot_unit, feat_type = spot_feat_type)
        if (!cluster_column %in% colnames(cm)) {
            stop(fname, " cluster column '", cluster_column, "' not found in ",
                "the cell metadata of '", spot_unit, "'.", call. = FALSE)
        }
        spot_expr <- getExpression(gobject, spat_unit = spot_unit,
            feat_type = spot_feat_type, values = spot_values,
            output = "matrix")
        cell_clusters <- stats::setNames(as.character(cm[[cluster_column]]),
            cm$cell_ID)
    }
    if (w[["proportion"]] > 0) {
        start_props <- getSpatialEnrichment(gobject, spat_unit = spot_unit,
            feat_type = spot_feat_type, name = deconv_name,
            output = "data.table")
    }

    # the cells' features, features x cells, as stored (a disk-backed matrix
    # stays on disk; the verb reads it in chunks)
    if (!is.null(dim_reduction_to_use)) {
        if (is.null(dim_reduction_name)) {
            avail <- list_dim_reductions(gobject, spat_unit = spat_unit,
                feat_type = feat_type)
            avail <- avail[avail$dim_type == dim_reduction_to_use, ]
            if (!nrow(avail)) {
                stop(fname, " no '", dim_reduction_to_use, "' reduction for [",
                    spat_unit, "][", feat_type, "]", call. = FALSE)
            }
            dim_reduction_name <- avail$name[[1]]
        }
        dr <- getDimReduction(gobject, spat_unit = spat_unit,
            feat_type = feat_type, reduction = "cells",
            reduction_method = dim_reduction_to_use,
            name = dim_reduction_name, output = "dimObj")
        feats <- dr[]
        if (!is.null(dimensions_to_use)) {
            feats <- feats[, dimensions_to_use, drop = FALSE]
        }
        feats <- t(feats)
        prov_src <- prov(dr)
    } else {
        ex <- getExpression(gobject, spat_unit = spat_unit,
            feat_type = feat_type, values = expression_values %null%
                .nd_first_expr(gobject, spat_unit, feat_type)$name,
            output = "exprObj")
        feats <- ex[]
        prov_src <- prov(ex)
    }

    res <- analyzeData(feats, param, groups = groups,
        sign_matrix = sign_matrix, spot_expr = spot_expr,
        cell_clusters = cell_clusters, start_props = start_props,
        verbose = verbose)
    model <- attr(res, "model")
    data.table::setattr(res, "model", NULL)
    types <- setdiff(colnames(res), "cell_ID")

    enr <- createSpatEnrObj(res,
        name = name,
        method = "nucleusDeconv",
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = prov_src,
        misc = list(
            model = model,
            spot_unit = spot_unit,
            deconv_name = deconv_name,
            features = dim_reduction_to_use %null% "expression",
            param = param
        ),
        verbose = FALSE
    )
    if (!isTRUE(return_gobject)) return(enr)

    gobject <- setGiotto(gobject, enr, verbose = FALSE)
    P <- as.matrix(res[, types, with = FALSE])
    spot_of <- groups[!duplicated(cell_ID)]
    meta <- data.table::data.table(
        cell_ID = res$cell_ID,
        type = types[max.col(P, ties.method = "first")],
        confidence = apply(P, 1L, max)
    )
    meta[, spot := spot_of$group[match(cell_ID, spot_of$cell_ID)]]
    data.table::setnames(meta, c("type", "confidence", "spot"),
        paste0(name, c("_type", "_confidence", "_spot")))
    gobject <- addCellMetadata(gobject,
        spat_unit = spat_unit, feat_type = feat_type,
        new_metadata = meta, by_column = TRUE, column_cell_ID = "cell_ID")

    update_giotto_params(gobject, description = "_nucleus_deconv",
        attachments = list(param = param))
}


#' @title Nucleus deconvolution on plain data
#' @name deconv_nucleus
#' @description
#' The [analyzeData()] method for a `nucleusDeconvParam`
#' ([deconvParam()]`("nucleus")`): train a cell typing model from spot-level
#' targets and type every cell. [runNucleusDeconv()] is the giotto object
#' wrapper and describes the method.
#' @inheritParams deconvolution_params
#' @param x cell features, features x cells: a matrix, `Matrix` or
#'   `DelayedMatrix` (read `chunk_size` cells at a time).
#' @param param a `nucleusDeconvParam`
#' @param groups data.frame with columns `group` (spot ID) and `cell_ID`:
#'   the spot each cell lies in.
#' @param spot_expr spot expression, log-scaled (base `param$logbase`),
#'   features x spots. Needed for the `dwls` loss.
#' @param cell_clusters cluster of each spot, named by spot ID. Needed for
#'   the `dwls` loss.
#' @param start_props starting cell type proportions of the spots: a
#'   data.frame with `cell_ID` (spot ID) and one column per cell type, or a
#'   spots x types matrix with row names. Needed for the `proportion` loss.
#' @param verbose be verbose
#' @param ... unused
#' @returns a `data.table` of `cell_ID` and one probability column per cell
#'   type, for every cell of `x`; the fitted model (a `bagModel`, see
#'   [predict.bagModel()]) is its `"model"` attribute.
#' @seealso [runNucleusDeconv()], the wrapper on a giotto object, in the
#'   spatial deconvolution family
#' @md
#' @export
setMethod("analyzeData",
    signature(x = "ANY", param = "nucleusDeconvParam"),
    function(x, param, ..., groups, sign_matrix, spot_expr = NULL,
            cell_clusters = NULL, start_props = NULL, verbose = NULL) {
        fname <- "[analyzeData(nucleusDeconvParam)]"
        if (length(dim(x)) != 2L || is.null(colnames(x))) {
            stop(fname, " `x` must be a features x cells matrix with cell IDs ",
                "as column names.", call. = FALSE)
        }
        types <- colnames(sign_matrix)
        if (is.null(types) || anyDuplicated(types)) {
            stop(fname, " `sign_matrix` needs unique cell types as column ",
                "names.", call. = FALSE)
        }
        w <- param$loss_weights
        warm <- param$warm
        losses <- list()
        if (w[["dwls"]] > 0) {
            if (is.null(spot_expr) || is.null(cell_clusters)) {
                stop(fname, " the dwls loss needs `spot_expr` and ",
                    "`cell_clusters`.", call. = FALSE)
            }
            .dwls_engine_check()
            design <- spatialDWLS::dwls_design(spot_expr, sign_matrix,
                cell_clusters, logbase = param$logbase)
            losses$dwls <- .bag_loss("dwls", design = design,
                weight = w[["dwls"]], phase = if (warm > 0L) "main" else "all")
        }
        if (w[["proportion"]] > 0) {
            if (is.null(start_props)) {
                stop(fname, " the proportion loss needs `start_props`.",
                    call. = FALSE)
            }
            losses$proportion <- .bag_loss("proportion",
                target = .nd_start_props(start_props, types),
                weight = w[["proportion"]],
                phase = if (warm > 0L) "warm" else "all")
        }
        if (w[["confidence"]] > 0) {
            losses$confidence <- .bag_loss("confidence",
                weight = w[["confidence"]])
        }
        if (!length(Filter(function(l) !is.null(l$groups), losses))) {
            stop(fname, " no loss on the spots.", call. = FALSE)
        }

        # the cells in spots, cells x features, read in chunks
        in_spot <- intersect(colnames(x), as.character(groups$cell_ID))
        X <- .nd_dense_cells(x, in_spot, param$chunk_size)
        model <- .bag_train(X, groups, losses,
            learner = .bag_learner(param$learner), types = types,
            epochs = param$epochs, lr = param$lr,
            batch_size = param$batch_size, wd = param$weight_decay,
            split = param$split, min_groups = param$min_groups,
            adam = param$adam, warm = warm, seed = param$seed,
            verbose = verbose)
        rm(X)

        # every cell
        P <- .nd_predict(model, x, chunk_size = param$chunk_size)
        out <- data.table::data.table(cell_ID = colnames(x), P)
        out <- .enrich_check_contract(out, "analyzeData(nucleusDeconvParam)")
        data.table::setattr(out, "model", model)
        out
    }
)


#' @title Lineage and confident subtype from cell type probabilities
#' @name hierarchicalCellTypes
#' @description
#' Read out cell type probabilities, from [runNucleusDeconv()] or any spatial
#' enrichment with one probability column per cell type, at two levels: the
#' lineage is the one with the highest summed probability of its types, and
#' the subtype is reported only when it holds at least `tau` of that
#' lineage's probability. Cells whose subtype is not confident keep their
#' lineage.
#' @inheritParams signature_analysis_params
#' @param feat_type feature type (e.g. "rna", "dna", "protein"). `NULL` takes
#'   the one the enrichment is stored under.
#' @param enrichment_name name of the spatial enrichment
#' @param lineage_map named character: the lineage of each cell type, named by
#'   cell type. Types missing from it are their own lineage.
#' @param tau numeric in \[0, 1\]. share of the lineage's probability the top
#'   subtype needs.
#' @param column_name character. the metadata column to write; also the
#'   prefix of the others.
#' @returns the giotto object with cell metadata columns `<column_name>`
#'   (the subtype when confident, the lineage otherwise),
#'   `<column_name>_lineage`, `<column_name>_subtype` (`NA` when not
#'   confident) and `<column_name>_share`; or that table.
#' @family spatial deconvolution
#' @md
#' @export
hierarchicalCellTypes <- function(gobject,
        spat_unit = NULL,
        feat_type = NULL,
        enrichment_name = "nucleusDeconv",
        lineage_map,
        tau = 0.7,
        column_name = "cell_type_hier",
        return_gobject = TRUE) {
    checkmate::assert_class(gobject, "giotto")
    checkmate::assert_character(lineage_map, names = "unique")
    checkmate::assert_number(tau, lower = 0, upper = 1)
    spat_unit <- set_default_spat_unit(gobject, spat_unit = spat_unit)
    if (is.null(feat_type)) {
        # the feature type the enrichment is stored under on this unit
        le <- list_spatial_enrichments(gobject, spat_unit = spat_unit)
        le <- le[le$name == enrichment_name]
        feat_type <- if (nrow(le)) le$feat_type[[1]] else
            set_default_feat_type(gobject, spat_unit = spat_unit)
    }
    enr <- getSpatialEnrichment(gobject, spat_unit = spat_unit,
        feat_type = feat_type, name = enrichment_name, output = "data.table")
    P <- as.matrix(enr[, setdiff(colnames(enr), "cell_ID"), with = FALSE])
    res <- .hier_read_out(P, lineage_map, tau)
    res <- data.table::data.table(cell_ID = enr$cell_ID, res)
    data.table::setnames(res, c("label", "lineage", "subtype", "share"),
        c(column_name, paste0(column_name, c("_lineage", "_subtype", "_share"))))
    if (!isTRUE(return_gobject)) return(res)
    addCellMetadata(gobject, spat_unit = spat_unit, feat_type = feat_type,
        new_metadata = res, by_column = TRUE, column_cell_ID = "cell_ID")
}

# label / lineage / subtype / share for each row of P (cells x types)
.hier_read_out <- function(P, lineage_map, tau) {
    types <- colnames(P)
    lin <- lineage_map[types]
    lin[is.na(lin)] <- types[is.na(lin)]
    lev <- unique(lin)
    LS <- vapply(lev, function(l) rowSums(P[, lin == l, drop = FALSE]),
        numeric(nrow(P)))
    LS <- matrix(LS, nrow(P), dimnames = list(NULL, lev))
    lpred <- lev[max.col(LS, ties.method = "first")]
    within <- P / pmax(LS[, lin, drop = FALSE], 1e-12)
    within[lin[col(P)] != lpred[row(P)]] <- -1
    top <- max.col(within, ties.method = "first")
    share <- within[cbind(seq_len(nrow(P)), top)]
    subtype <- ifelse(share >= tau, types[top], NA_character_)
    data.frame(
        label = ifelse(is.na(subtype), lpred, subtype),
        lineage = lpred,
        subtype = subtype,
        share = share,
        stringsAsFactors = FALSE
    )
}

# Cells of `spat_unit` (as points at their spatial locations) in the polygons
# of `spot_unit`: a table of group (spot ID) and cell_ID. The same relation
# calculateLabelProportions(group_method = "polygon") uses.
.nd_groups <- function(gobject, spot_unit, spat_unit) {
    # NSE vars
    group <- cell_ID <- NULL

    spots <- getPolygonInfo(gobject, name = spot_unit,
        return_giottoPolygon = TRUE, verbose = FALSE)
    sl <- getSpatialLocations(gobject, spat_unit = spat_unit,
        output = "spatLocsObj", verbose = FALSE)
    rel <- relate(spots, createGiottoPoints(as.points(sl)),
        relation = "intersects", pairs = TRUE, output = "data.table",
        use_names = TRUE)
    data.table::setnames(rel, c("x", "y"), c("group", "cell_ID"))
    rel[, group := as.character(group)]
    rel[, cell_ID := as.character(cell_ID)]
    rel
}

# Starting proportions (spots x types): the cell types `types` of a
# data.frame (`cell_ID` + one column per type) or a matrix with row names,
# spots without any proportion dropped, rows renormalised.
.nd_start_props <- function(props, types) {
    if (is.data.frame(props)) {
        miss <- setdiff(types, colnames(props))
        if (length(miss)) {
            stop("[runNucleusDeconv] the starting proportions have no ",
                "column for cell types ", paste(miss, collapse = ", "), ".",
                call. = FALSE)
        }
        P <- as.matrix(as.data.frame(props)[, types, drop = FALSE])
        rownames(P) <- as.character(props$cell_ID)
    } else {
        P <- as.matrix(props)
        miss <- setdiff(types, colnames(P))
        if (length(miss)) {
            stop("[runNucleusDeconv] the starting proportions have no ",
                "column for cell types ", paste(miss, collapse = ", "), ".",
                call. = FALSE)
        }
        P <- P[, types, drop = FALSE]
    }
    P[is.na(P)] <- 0
    P <- P[rowSums(P) > 0, , drop = FALSE]
    P / rowSums(P)
}

# The first expression of `spat_unit` (and `feat_type`, when given): a list of
# its feat_type and name.
.nd_first_expr <- function(gobject, spat_unit, feat_type = NULL) {
    ex <- list_expression(gobject, spat_unit = spat_unit)
    if (!is.null(ex) && !is.null(feat_type)) ex <- ex[ex$feat_type == feat_type]
    if (is.null(ex) || nrow(ex) == 0L) {
        stop("[runNucleusDeconv] no features (expression) for spatial unit '",
            spat_unit, "'", if (!is.null(feat_type)) paste0(
                " and feature type '", feat_type, "'"), ".", call. = FALSE)
    }
    list(feat_type = ex$feat_type[[1]], name = ex$name[[1]])
}

# Cells `ids` of a features x cells matrix as a dense cells x features
# matrix, densified `chunk_size` cells at a time (a disk-backed matrix is
# never read whole).
.nd_dense_cells <- function(x, ids, chunk_size = 20000L) {
    j <- match(ids, colnames(x))
    starts <- seq(1L, max(length(j), 1L), by = chunk_size)
    X <- do.call(rbind, lapply(starts, function(s) {
        k <- j[s:min(s + chunk_size - 1L, length(j))]
        t(as.matrix(x[, k, drop = FALSE]))
    }))
    dimnames(X) <- list(ids, rownames(x))
    X
}

# Predictions for every cell of a features x cells matrix, densified in
# chunks of cells.
.nd_predict <- function(model, x, chunk_size = 20000L) {
    n <- ncol(x)
    starts <- seq(1L, max(n, 1L), by = chunk_size)
    do.call(rbind, lapply(starts, function(s) {
        k <- s:min(s + chunk_size - 1L, n)
        .bag_predict(model, t(as.matrix(x[, k, drop = FALSE])),
            chunk_size = chunk_size)
    }))
}
