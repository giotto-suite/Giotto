## create spatial enrichment matrix ####

#' @title PAGE feature enrichment
#' @name enrichment_PAGE
#' @description
#' Expression feature-based enrichment scoring of labels. \cr
#' A binary matrix of signature features (e.g. for cell types or processes) can
#' either be directly provided or converted from a list using
#' `makeSignMatrixPAGE()`. This matrix is then used with `runPAGEEnrich()` in
#' order to calculate feature signature enrichment scores per spatial position
#' using PAGE.
#' @inheritParams signature_analysis_params
#' @inheritParams enrichment_params
#' @param sign_names `character` vector with names (labels) for each provided
#' feat signature
#' @param sign_list list of feats in signature
#' @param min_overlap_genes minimum number of overlapping features in
#' `sign_matrix` required to calculate enrichment (PAGE)
#' @param include_depletion test depletion as well as enrichment, on the
#' absolute z-score (default = FALSE)
#' @param n_times no longer used: PAGE p-values come from the permutation null
#' in closed form; kept so existing calls still run
#' @param max_block no longer used; kept so existing calls still run
#' @param verbose be verbose
#' @returns `matrix` (`makeSignMatrixPAGE()`); `runPAGEEnrich()` returns a
#' `giotto` (`return_gobject = TRUE`), else a `spatEnrObj`, or with
#' `p_value = TRUE` a list of them named by enrichment: the scores, `_p` and
#' `_padj`
#' @details
#' The enrichment Z score is calculated by using method (PAGE) from
#' Kim SY et al., BMC bioinformatics, 2005 as \cr
#' \eqn{Z = ((Sm – mu)*m^(1/2)) / delta}. \cr
#' For each gene in each spot, mu is the fold change values versus the mean
#' expression and delta is the standard deviation. Sm is the mean fold change
#' value of a specific marker gene set and  m is the size of a given marker
#' gene set.
#' @family feature set enrichment
#' @md
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' sign_list <- list(
#'     cell_type1 = c(
#'         "Bcl11b", "Lmo1", "F3", "Cnih3", "Ppp1r3c",
#'         "Rims2", "Gfap", "Gjc3", "Chrna4", "Prkcd"
#'     ),
#'     cell_type2 = c(
#'         "Prr18", "Grb14", "Tprn", "Clic1", "Olig2", "Hrh3",
#'         "Tmbim1", "Carhsp1", "Tmem88b", "Ugt8a"
#'     ),
#'     cell_type2 = c(
#'         "Arpp19", "Lamp5", "Galnt6", "Hlf", "Hs3st2",
#'         "Tbr1", "Myl4", "Cygb", "Ttc9b", "Ipcef1"
#'     )
#' )
#'
#' sm <- makeSignMatrixPAGE(
#'     sign_names = c("cell_type1", "cell_type2", "cell_type3"),
#'     sign_list = sign_list
#' )
#'
#' g <- runPAGEEnrich(
#'     gobject = g,
#'     sign_matrix = sm,
#'     min_overlap_genes = 2
#' )
#'
#' spatPlot2D(g,
#'     cell_color = "cell_type2",
#'     spat_enr_names = "PAGE",
#'     color_as_factor = FALSE
#' )
NULL

#' @rdname enrichment_PAGE
#' @export
makeSignMatrixPAGE <- function(
        sign_names,
        sign_list) {
    ## check input
    if (!inherits(sign_list, "list")) {
        stop("sign_list needs to be a list of signatures for each cell type /
            process")
    }
    if (length(sign_names) != length(sign_list)) {
        stop("the number of names needs to match the number of signatures
            provided")
    }

    ## create genes and signatures
    genes <- do.call("c", sign_list)
    types <- lapply(seq_along(sign_names), FUN = function(x) {
        subset <- sign_list[[x]]
        name_subset <- sign_names[[x]]

        res <- rep(x = name_subset, length(subset))
    })
    mydt <- data.table::data.table(
        genes = genes, types = unlist(types), value = 1
    )

    # convert data.table to signature matrix
    dtmatrix <- data.table::dcast.data.table(
        mydt,
        formula = genes ~ types, value.var = "value", fill = 0
    )
    final_sig_matrix <- Matrix::as.matrix(dtmatrix[, -1])
    rownames(final_sig_matrix) <- dtmatrix$genes

    return(final_sig_matrix)
}



## create spatialDWLS matrix ####

#' @title Build a DWLS signature matrix from a matrix
#' @name makeSignMatrixDWLSfromMatrix
#' @description Convert a single-cell RNAseq matrix into the mean-expression
#' reference \code{\link{runDWLSDeconv}} expects: signature features by cell
#' type, each entry the mean expression of that feature in that type.
#' @param matrix scRNA-seq matrix
#' @param sign_gene features to use, typically differentially expressed ones
#' @param cell_type_vector vector with cell types (length = ncol(matrix))
#' @returns matrix of mean expression, features by cell type
#' @md
#' @family spatial deconvolution
#' @seealso \code{\link{runDWLSDeconv}}
#' @examples
#' sign_gene <- c(
#'     "Bcl11b", "Lmo1", "F3", "Cnih3", "Ppp1r3c", "Rims2", "Gfap",
#'     "Gjc3", "Chrna4", "Prkcd", "Prr18", "Grb14", "Tprn", "Clic1", "Olig2",
#'     "Hrh3", "Tmbim1", "Carhsp1", "Tmem88b", "Ugt8a", "Arpp19", "Lamp5",
#'     "Galnt6", "Hlf", "Hs3st2", "Tbr1", "Myl4", "Cygb", "Ttc9b", "Ipcef1"
#' )
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 3), nrow = length(sign_gene))
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- c("cell_type1", "cell_type2", "cell_type3")
#'
#' makeSignMatrixDWLSfromMatrix(
#'     matrix = sign_matrix, sign_gene = sign_gene,
#'     cell_type_vector = c("cell_type1", "cell_type2", "cell_type3")
#' )
#' @export
makeSignMatrixDWLSfromMatrix <- function(
        matrix,
        sign_gene,
        cell_type_vector) {
    # 1. check if cell_type_vector and matrix are compatible
    if (ncol(matrix) != length(cell_type_vector)) {
        stop("ncol(matrix) needs to be the same as length(cell_type_vector)")
    }

    # check input for sign_gene
    if (!is.character(sign_gene)) {
        stop("sign_gene needs to be a character vector of cell type specific
            genes")
    }


    # 2. get the common genes from the matrix and vector of signature genes
    intersect_sign_gene <- intersect(rownames(matrix), sign_gene)
    matrix_subset <- matrix[intersect_sign_gene, ]


    # 3. for each cell type
    # calculate average expression for all signature genes
    signMatrix <- matrix(
        data = NA,
        nrow = nrow(matrix_subset),
        ncol = length(unique(cell_type_vector))
    )

    for (cell_type_i in seq_along(unique(cell_type_vector))) {
        cell_type <- unique(cell_type_vector)[cell_type_i]
        selected_cells <- colnames(matrix_subset)[cell_type_vector == cell_type]
        mean_expr_in_selected_cells <- rowMeans_flex(matrix_subset[
            , selected_cells
        ])

        signMatrix[, cell_type_i] <- mean_expr_in_selected_cells
    }

    rownames(signMatrix) <- rownames(matrix_subset)
    colnames(signMatrix) <- unique(cell_type_vector)

    return(signMatrix)
}



#' @title Build a DWLS signature matrix from a Giotto object
#' @description Convert expression held in a Giotto object into the
#' mean-expression reference \code{\link{runDWLSDeconv}} expects: signature
#' features by cell type, each entry the mean expression of that feature in
#' that type. A vector for \code{cell_type_vector} can be taken from the cell
#' metadata (\code{\link{pDataDT}}).
#' @inheritParams signature_analysis_params
#' @param reverse_log reverse a log-normalized expression matrix
#' @param log_base the logarithm base (default = 2)
#' @param sign_gene features to use, typically differentially expressed ones
#' @param cell_type_vector vector with cell types (length = ncol(matrix))
#' @param cell_type deprecated, use \code{cell_type_vector}
#' @returns matrix of mean expression, features by cell type
#' @md
#' @family spatial deconvolution
#' @seealso \code{\link{runDWLSDeconv}}
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' sign_gene <- c(
#'     "Bcl11b", "Lmo1", "F3", "Cnih3", "Ppp1r3c", "Rims2", "Gfap",
#'     "Gjc3", "Chrna4", "Prkcd", "Prr18", "Grb14", "Tprn", "Clic1", "Olig2",
#'     "Hrh3", "Tmbim1", "Carhsp1", "Tmem88b", "Ugt8a", "Arpp19", "Lamp5",
#'     "Galnt6", "Hlf", "Hs3st2", "Tbr1", "Myl4", "Cygb", "Ttc9b", "Ipcef1"
#' )
#'
#' makeSignMatrixDWLS(
#'     gobject = g, sign_gene = sign_gene,
#'     cell_type_vector = pDataDT(g)[["leiden_clus"]]
#' )
#' @export
makeSignMatrixDWLS <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        expression_values = c("normalized", "scaled", "custom"),
        reverse_log = TRUE,
        log_base = 2,
        sign_gene,
        cell_type_vector,
        cell_type = NULL) {
    ## deprecated arguments
    if (!is.null(cell_type)) {
        warning("cell_type is deprecated, use cell_type_vector in the future")
        cell_type_vector <- cell_type
    }


    # Set feat_type and spat_unit
    spat_unit <- set_default_spat_unit(
        gobject = gobject,
        spat_unit = spat_unit
    )
    feat_type <- set_default_feat_type(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type
    )

    ## 1. expression matrix
    values <- match.arg(
        expression_values,
        unique(c("normalized", "scaled", "custom", expression_values))
    )
    expr_values <- getExpression(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type,
        values = values,
        output = "exprObj"
    )

    ## 2. read only the signature features, in the matrix's own row order;
    ## a disk-backed expression is read into memory here
    all_feats <- rownames(expr_values[])
    keep <- all_feats %in% sign_gene
    # with no signature feature present, one other row lets
    # makeSignMatrixDWLSfromMatrix() return its empty reference as before
    if (!any(keep) && length(keep)) keep[[1L]] <- TRUE
    expr_mat <- .read_expr_matrix(expr_values[], feats = all_feats[keep])

    ## 3. reverse log-normalization
    if (reverse_log == TRUE) {
        expr_mat <- log_base^expr_mat - 1
    }

    ## 4. run signature matrix function
    res <- makeSignMatrixDWLSfromMatrix(
        matrix = expr_mat,
        sign_gene = sign_gene,
        cell_type_vector = cell_type_vector
    )

    return(res)
}





#' @title Build a rank signature matrix
#' @description Convert a single-cell count matrix and its cluster assignments
#' into the rank matrix [runRankEnrich()] expects.
#' @param sc_matrix matrix of single-cell RNAseq expression data
#' @param sc_cluster_ids vector of cluster ids
#' @param ties_method how to rank tied expression values, `"average"`
#' (default) or `"max"`; `"random"` is also accepted here
#' @param gobject giotto object. When given, only features present in both
#' datasets are kept.
#' @returns matrix
#' @md
#' @family feature set enrichment
#' @seealso \code{\link{runRankEnrich}}
#' @examples
#' sign_gene <- c(
#'     "Bcl11b", "Lmo1", "F3", "Cnih3", "Ppp1r3c", "Rims2", "Gfap",
#'     "Gjc3", "Chrna4", "Prkcd", "Prr18", "Grb14", "Tprn", "Clic1", "Olig2",
#'     "Hrh3", "Tmbim1", "Carhsp1", "Tmem88b", "Ugt8a", "Arpp19", "Lamp5",
#'     "Galnt6", "Hlf", "Hs3st2", "Tbr1", "Myl4", "Cygb", "Ttc9b", "Ipcef1"
#' )
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 3), nrow = length(sign_gene))
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- c("cell_type1", "cell_type2", "cell_type3")
#'
#' makeSignMatrixRank(
#'     sc_matrix = sign_matrix,
#'     sc_cluster_ids = c("cell_type1", "cell_type2", "cell_type3")
#' )
#' @export
makeSignMatrixRank <- function(
        sc_matrix,
        sc_cluster_ids,
        ties_method = c("average", "random", "max"),
        gobject = NULL) {
    if (inherits(sc_matrix, "exprObj")) {
        sc_matrix <- sc_matrix[]
    }
    if (!inherits(sc_matrix, c("matrix", "Matrix", "DelayedArray"))) {
        stop("'sc_matrix' must be a matrix input")
    }

    # select ties_method
    ties_method <- match.arg(ties_method,
        choices = c("average", "random", "max"))

    # check input
    if (length(sc_cluster_ids) != ncol(sc_matrix)) {
        stop("Number of columns of the scRNAseq matrix needs to have the same
            length as the cluster ids")
    }

    mean_list <- list()
    group_list <- list()
    total_nr_genes <- nrow(sc_matrix)

    # calculate means for each cluster group
    for (group in seq_along(unique(sc_cluster_ids))) {
        group_id <- unique(sc_cluster_ids)[group]
        cell_ind <- which(sc_cluster_ids == group_id)
        cluster_rowmeans <- rowMeans_flex(sc_matrix[, cell_ind])
        mean_list[[group_id]] <- cluster_rowmeans
        group_list[[group]] <- rep(group_id, total_nr_genes)
    }

    mean_list_res <- data.table::as.data.table(do.call("c", mean_list))
    group_list_res <- data.table::as.data.table(do.call("c", group_list))

    # average expression for all cells
    av_expression <- rowMeans_flex(sc_matrix)
    av_expression_res <- rep(av_expression, length(unique(sc_cluster_ids)))

    gene_names <- rownames(sc_matrix)
    gene_names_res <- rep(gene_names, length(unique(sc_cluster_ids)))

    # create data.table with genes, mean expression per cluster, mean
    # expression overall and cluster ids
    comb_dt <- data.table::data.table(
        genes = gene_names_res,
        mean_expr = mean_list_res[[1]],
        av_expr = av_expression_res,
        clusters = group_list_res[[1]]
    )

    # data.table variables
    fold <- mean_expr <- av_expr <- rankFold <- clusters <- NULL

    # calculate fold change and rank of fold-change
    comb_dt[, fold := log2(mean_expr + 1) - log2(av_expr + 1)]
    comb_dt[, rankFold := data.table::frank(
        -fold,
        ties.method = ties_method
    ), by = clusters]

    # create matrix
    comb_rank_mat <- data.table::dcast.data.table(
        data = comb_dt, genes ~ clusters, value.var = "rankFold"
    )
    comb_rank_matrix <- dt_to_matrix(comb_rank_mat)
    comb_rank_matrix <- comb_rank_matrix[
        rownames(sc_matrix), unique(sc_cluster_ids)
    ]

    return(comb_rank_matrix)
}



# * ####
## spatial enrichment functions ####


#' @rdname enrichment_PAGE
#' @export
runPAGEEnrich <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        sign_matrix,
        expression_values = c("normalized", "scaled", "custom"),
        min_overlap_genes = 5,
        reverse_log_scale = TRUE,
        logbase = 2,
        output_enrichment = c("original", "zscore"),
        p_value = FALSE,
        include_depletion = FALSE,
        n_times = 1000,
        max_block = 20e6,
        name = NULL,
        verbose = TRUE,
        return_gobject = TRUE) {
    # `match.arg(x, choices)` returns choices[[1]] only when `x` is *identical*
    # to `choices`, order included. That made this idiom depend on the caller's
    # default vector matching the hardcoded list exactly -- it broke once for
    # runRankEnrich()'s own default, and again when runSpatialEnrich() forwarded
    # its shorter default here. Taking the first element is what match.arg does
    # for a default anyway, and it validates a single value the same as before.
    values <- match.arg(
        expression_values[[1L]],
        unique(c("normalized", "scaled", "custom", expression_values))
    )
    output_enrichment <- match.arg(
        output_enrichment, choices = c("original", "zscore")
    )
    if (is.null(name)) name <- "PAGE"

    param <- enrichParam("PAGE",
        min_overlap_genes = min_overlap_genes,
        reverse_log_scale = reverse_log_scale,
        logbase = logbase,
        output_enrichment = output_enrichment,
        p_value = p_value,
        include_depletion = include_depletion,
        n_times = n_times,
        max_block = max_block,
        verbose = verbose
    )

    out <- .enrich_run(
        gobject = gobject, param = param, sign_matrix = sign_matrix,
        method = "PAGE", name = name,
        spat_unit = spat_unit, feat_type = feat_type,
        values = values, expression_values = expression_values,
        misc = list(
            expr_values_used = expression_values,
            reverse_log_scale = reverse_log_scale,
            logbase = logbase,
            p_values_calculated = p_value,
            output_enrichment_scores = output_enrichment,
            include_depletion = include_depletion
        ),
        history = c(
            "method used" = "PAGE",
            "enrichment name" = name,
            "expression values" = expression_values,
            "reverse log scale" = reverse_log_scale,
            "logbase" = logbase,
            "output enrichment scores" = output_enrichment,
            "p values calculated" = p_value,
            "include depletion" = include_depletion
        ),
        return_gobject = return_gobject
    )

    if (isTRUE(return_gobject)) out$gobject else out$enrObj
}


#' @title Rank permutation
#' @description creates permutation for the rankEnrich test
#' @returns data.frame
#' @keywords internal
.do_rank_permutation <- function(sc_gene, n) {
    random_df <- data.frame(matrix(ncol = n, nrow = length(sc_gene)))
    for (i in seq_len(n)) {
        GiottoUtils::local_seed(i)
        random_rank <- sample(
            seq_along(sc_gene), length(sc_gene),
            replace = FALSE
        )
        random_df[, i] <- random_rank
    }
    rownames(random_df) <- sc_gene
    return(random_df)
}


#' @title Rank-based feature signature enrichment
#' @description Score each spatial position against cell type or process
#' signatures using a rank-biased-precision approach. Genes are ranked across
#' cells and those ranks are then ranked within each cell, so the score depends
#' on relative ordering rather than on absolute expression.
#' @inheritParams signature_analysis_params
#' @inheritParams enrichment_params
#' @param reverse_log_scale `r lifecycle::badge("deprecated")` ignored; see
#' Details.
#' @param logbase `r lifecycle::badge("deprecated")` ignored; see Details.
#' @param ties_method how to rank tied expression values, `"average"`
#' (default) or `"max"`
#' @param n_times number of permutation iterations to calculate p-value
#' @param rbp_p fractional binarization threshold (default = 0.99)
#' @param num_agg number of top genes to aggregate (default = 100)
#' @returns `giotto` (`return_gobject = TRUE`), else a `spatEnrObj`, or with
#' `p_value = TRUE` a list of them named by enrichment: the scores, `_p` and
#' `_padj`
#' @details
#' sign_matrix: a rank-fold matrix with genes as row names and cell-types as
#' column names.
#' Alternatively a scRNA-seq matrix and vector with clusters can be provided
#' to makeSignMatrixRank, which will create the matrix for you. \cr
#'
#' First a new rank is calculated as R = (R1*R2)^(1/2), where R1 is the rank of
#' fold-change for each gene in each spot and R2 is the rank of each marker in
#' each cell type.
#' The Rank-Biased Precision is then calculated as:
#' RBP = (1 - 0.99) * (0.99)^(R - 1)
#' and the final enrichment score is then calculated as the sum of top 100 RBPs.
#'
#' `reverse_log_scale` and `logbase` are ignored, and cannot be made to work:
#' the statistic is a rank of a rank, and ranking is invariant to any monotonic
#' per-gene transform, so no value of either argument can move a single rank.
#' Use [runPAGEEnrich()] or [runHyperGeometricEnrich()] if the reverse-log step
#' needs to matter.
#' @md
#' @family feature set enrichment
#' @seealso \code{\link{makeSignMatrixRank}}
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' x <- findMarkers_one_vs_all(g,
#'     cluster_column = "leiden_clus", min_feats = 20
#' )
#' sign_gene <- x$feats
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 8, mean = 10),
#'     nrow = length(sign_gene)
#' )
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- paste0("celltype_", unique(x$cluster))
#'
#' runRankEnrich(
#'     gobject = g, sign_matrix = sign_matrix,
#'     expression_values = "normalized"
#' )
#' @export
runRankEnrich <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        sign_matrix,
        expression_values = c("normalized", "raw", "scaled", "custom"),
        reverse_log_scale = TRUE,
        logbase = 2,
        output_enrichment = c("original", "zscore"),
        ties_method = c("average", "max"),
        p_value = FALSE,
        n_times = 1000,
        rbp_p = 0.99,
        num_agg = 100,
        name = NULL,
        return_gobject = TRUE) {
    ties_method <- match.arg(ties_method, choices = c("average", "max"))

    # `reverse_log_scale` and `logbase` cannot affect a rank statistic. Warn
    # only when one is passed explicitly -- a call relying on the defaults is
    # not doing anything wrong and should stay quiet.
    .rank_inert <- paste(
        "Rank enrichment ranks genes across cells and then ranks those ranks",
        "within each cell. Ranking is invariant to any monotonic per-gene",
        "transform, so no value of this argument can change the result.",
        "Use runPAGEEnrich() or runHyperGeometricEnrich() if the reverse-log",
        "step needs to matter."
    )
    if (!missing(reverse_log_scale)) {
        deprecate_warn("4.3.0", "runRankEnrich(reverse_log_scale)",
            details = .rank_inert)
    }
    if (!missing(logbase)) {
        deprecate_warn("4.3.0", "runRankEnrich(logbase)",
            details = .rank_inert)
    }

    # The choices have to start with this function's own formal default, or
    # match.arg() sees a length-4 arg that is not identical to choices and
    # errors. "raw" sits second here and third in the sibling functions.
    # `match.arg(x, choices)` returns choices[[1]] only when `x` is *identical*
    # to `choices`, order included. That made this idiom depend on the caller's
    # default vector matching the hardcoded list exactly -- it broke once for
    # runRankEnrich()'s own default, and again when runSpatialEnrich() forwarded
    # its shorter default here. Taking the first element is what match.arg does
    # for a default anyway, and it validates a single value the same as before.
    values <- match.arg(
        expression_values[[1L]],
        unique(c("normalized", "raw", "scaled", "custom", expression_values))
    )
    output_enrichment <- match.arg(
        output_enrichment, choices = c("original", "zscore")
    )
    if (is.null(name)) name <- "rank"

    param <- enrichParam("rank",
        reverse_log_scale = reverse_log_scale,
        logbase = logbase,
        output_enrichment = output_enrichment,
        ties_method = ties_method,
        p_value = p_value,
        n_times = n_times,
        rbp_p = rbp_p,
        num_agg = num_agg
    )

    out <- .enrich_run(
        gobject = gobject, param = param, sign_matrix = sign_matrix,
        method = "rank", name = name,
        spat_unit = spat_unit, feat_type = feat_type,
        values = values, expression_values = expression_values,
        # "raw" is the one values slot that can still hold a sparse matrix the
        # rank sweep cannot index into
        densify = identical(values, "raw"),
        misc = list(
            expr_values_used = expression_values,
            reverse_log_scale = reverse_log_scale,
            logbase = logbase,
            p_values_calculated = p_value,
            output_enrichment_scores = output_enrichment,
            nr_permutations = n_times
        ),
        history = c(
            "method used" = "rank",
            "enrichment name" = name,
            "expression values" = expression_values,
            "reverse log scale" = reverse_log_scale,
            "logbase" = logbase,
            "output enrichment scores" = output_enrichment,
            "p values calculated" = p_value,
            "nr permutations" = n_times
        ),
        return_gobject = return_gobject
    )

    if (isTRUE(return_gobject)) out$gobject else out$enrObj
}




#' @title Hypergeometric feature signature enrichment
#' @description Score each spatial position against cell type or process
#' signatures with a hypergeometric test. Each cell's most highly expressed
#' features are binarized, and each signature is tested for over-representation
#' among them.
#' @inheritParams signature_analysis_params
#' @inheritParams enrichment_params
#' @param top_percentage percentage of features per cell treated as expressed
#' when binarizing (default = 5)
#' @returns `giotto` (`return_gobject = TRUE`), else a `spatEnrObj`, or with
#' `p_value = TRUE` a list of them named by enrichment: the scores, `_p` and
#' `_padj`
#' @details The enrichment score is calculated based on the p-value from the
#' hypergeometric test, -log10(p-value).
#' @md
#' @family feature set enrichment
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' x <- findMarkers_one_vs_all(g,
#'     cluster_column = "leiden_clus", min_feats = 20
#' )
#' sign_gene <- x$feats
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 8, mean = 10),
#'     nrow = length(sign_gene)
#' )
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- paste0("celltype_", unique(x$cluster))
#'
#' runHyperGeometricEnrich(gobject = g, sign_matrix = sign_matrix)
#' @export
runHyperGeometricEnrich <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        sign_matrix,
        expression_values = c("normalized", "scaled", "custom"),
        reverse_log_scale = TRUE,
        logbase = 2,
        top_percentage = 5,
        output_enrichment = c("original", "zscore"),
        p_value = FALSE,
        name = NULL,
        return_gobject = TRUE) {
    # `match.arg(x, choices)` returns choices[[1]] only when `x` is *identical*
    # to `choices`, order included. That made this idiom depend on the caller's
    # default vector matching the hardcoded list exactly -- it broke once for
    # runRankEnrich()'s own default, and again when runSpatialEnrich() forwarded
    # its shorter default here. Taking the first element is what match.arg does
    # for a default anyway, and it validates a single value the same as before.
    values <- match.arg(
        expression_values[[1L]],
        unique(c("normalized", "scaled", "custom", expression_values))
    )
    output_enrichment <- match.arg(
        output_enrichment, choices = c("original", "zscore")
    )
    if (is.null(name)) name <- "hypergeometric"

    param <- enrichParam("hypergeometric",
        reverse_log_scale = reverse_log_scale,
        logbase = logbase,
        top_percentage = top_percentage,
        output_enrichment = output_enrichment,
        p_value = p_value
    )

    out <- .enrich_run(
        gobject = gobject, param = param, sign_matrix = sign_matrix,
        method = "hypergeometric", name = name,
        spat_unit = spat_unit, feat_type = feat_type,
        values = values, expression_values = expression_values,
        misc = list(
            expr_values_used = expression_values,
            reverse_log_scale = reverse_log_scale,
            logbase = logbase,
            top_percentage = top_percentage,
            p_values_calculated = p_value,
            output_enrichment_scores = output_enrichment
        ),
        history = c(
            "method used" = "hypergeometric",
            "enrichment name" = name,
            "expression values" = expression_values,
            "reverse log scale" = reverse_log_scale,
            "logbase" = logbase,
            "top percentage" = top_percentage,
            "output enrichment scores" = output_enrichment,
            "p values calculated" = p_value
        ),
        return_gobject = return_gobject
    )

    if (isTRUE(return_gobject)) out$gobject else out$enrObj
}





#' @title Feature signature enrichment, any method
#' @description Score each spatial position against cell type or process
#' signatures, dispatching to one of the three enrichment methods. A thin
#' router: every argument is forwarded to the chosen method, and the result is
#' whatever that method returns.
#' @inheritParams signature_analysis_params
#' @inheritParams enrichment_params
#' @param enrich_method method for gene signature enrichment calculation
#' @param min_overlap_genes minimum number of overlapping features in
#' `sign_matrix` required to calculate enrichment (PAGE)
#' @param include_depletion (PAGE) test depletion as well as enrichment, on
#' the absolute z-score (default = FALSE)
#' @param ties_method (rank) how to rank tied expression values, `"average"`
#' (default) or `"max"`
#' @param n_times (rank) number of permutation iterations to calculate
#' p-value
#' @param rbp_p (rank) fractional binarization threshold (default = 0.99)
#' @param num_agg (rank) number of top genes to aggregate (default = 100)
#' @param max_block no longer used; kept so existing calls still run
#' @param top_percentage (hyper) percentage of features per cell treated as
#' expressed when binarizing (default = 5)
#' @param verbose be verbose
#' @returns Giotto object or enrichment results if return_gobject = FALSE
#' @details For details see the individual functions:
#'   * **PAGE:** \code{\link{runPAGEEnrich}}
#'   * **Rank:** \code{\link{runRankEnrich}}
#'   * **Hypergeometric:** \code{\link{runHyperGeometricEnrich}}
#'
#' `reverse_log_scale` and `logbase` are ignored when
#' `enrich_method = "rank"`, and passing either warns. See [runRankEnrich()].
#' @family feature set enrichment
#' @md
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' x <- findMarkers_one_vs_all(g,
#'     cluster_column = "leiden_clus", min_feats = 20
#' )
#' sign_gene <- x$feats
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 8, mean = 10),
#'     nrow = length(sign_gene)
#' )
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- paste0("celltype_", unique(x$cluster))
#'
#' runSpatialEnrich(gobject = g, sign_matrix = sign_matrix)
#' @export
runSpatialEnrich <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        enrich_method = c("PAGE", "rank", "hypergeometric"),
        sign_matrix,
        expression_values = c("normalized", "scaled", "custom"),
        min_overlap_genes = 5,
        reverse_log_scale = TRUE,
        logbase = 2,
        p_value = FALSE,
        n_times = 1000,
        rbp_p = 0.99,
        num_agg = 100,
        max_block = 20e6,
        top_percentage = 5,
        output_enrichment = c("original", "zscore"),
        name = NULL,
        verbose = TRUE,
        # Appended rather than grouped with the arguments they belong beside:
        # inserting them mid-list shifts every positional argument after it,
        # so a caller passing past `p_value` positionally would silently bind
        # the wrong one.
        include_depletion = FALSE,
        ties_method = c("average", "max"),
        return_gobject = TRUE) {
    enrich_method <- match.arg(
        enrich_method,
        choices = c("PAGE", "rank", "hypergeometric")
    )
    output_enrichment <- match.arg(
        output_enrichment,
        choices = c("original", "zscore")
    )
    ties_method <- match.arg(ties_method, choices = c("average", "max"))

    if (identical(enrich_method, "rank")) {
        for (a in c("reverse_log_scale", "logbase")) {
            if (!eval(call("missing", as.name(a)))) {
                deprecate_warn("4.3.0",
                    sprintf("runSpatialEnrich(%s)", a),
                    details = paste(
                        "Ignored when enrich_method = \"rank\": ranking is",
                        "invariant to any monotonic per-gene transform, so no",
                        "value of this argument can change the result."
                    ))
            }
        }
    }

    # Shared by all three; the method-specific arguments are added below.
    # Every formal of this function reaches exactly one method -- see
    # test-spatial-enrichment.R, which asserts it rather than trusting it.
    common <- list(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type,
        sign_matrix = sign_matrix,
        expression_values = expression_values,
        reverse_log_scale = reverse_log_scale,
        logbase = logbase,
        output_enrichment = output_enrichment,
        p_value = p_value,
        name = name,
        return_gobject = return_gobject
    )

    switch(enrich_method,
        "PAGE" = do.call(runPAGEEnrich, c(common, list(
            min_overlap_genes = min_overlap_genes,
            include_depletion = include_depletion,
            n_times = n_times,
            max_block = max_block,
            verbose = verbose
        ))),
        # `reverse_log_scale` / `logbase` are dropped for rank rather than
        # forwarded. They are inert there, and forwarding them would fire
        # runRankEnrich()'s deprecation on every routed call including ones
        # that never mentioned them. The warning below keeps it at the layer
        # the user actually called.
        "rank" = do.call(runRankEnrich, c(
            common[setdiff(names(common),
                           c("reverse_log_scale", "logbase"))],
            list(
                ties_method = ties_method,
                n_times = n_times,
                rbp_p = rbp_p,
                num_agg = num_agg
            )
        )),
        "hypergeometric" = do.call(runHyperGeometricEnrich, c(common, list(
            top_percentage = top_percentage
        )))
    )
}




# * ####
## spatial autocorrelation functions ####


#' @title Spatial autocorrelation
#' @name spatialAutoCorGlobalLocal
#' @param gobject giotto object
#' @param spat_unit spatial unit
#' @param feat_type feature type
#' @param feats features (expression) on which to run autocorrelation.
#' (leaving as NULL means that all features will be tested)
#' @param method method of autocorrelation. See details (default = 'moran')
#' @param data_to_use if using data from gobject, whether to test using
#' expression ('expression') or cell metadata ('cell_meta')
#' @param expression_values name of expression information to use
#' @param meta_cols columns in cell metadata to test
#' @param spatial_network_to_use spatial network to use
#' @param wm_method type of weight matrix to generate from spatial network
#' if no weight matrix is found attached to the spatial network
#' @param wm_name name of attached weight matrix to use
#' @param node_values alternative method of directly supplying a set of node
#' values
#' @param weight_matrix alternative method of directly supplying a spatial
#' weight matrix
#' @param test_method method to test values for significance (default is no
#' testing). `"monte_carlo"` permutes the values `mc_nsim` times;
#' `"analytic"` uses the closed-form randomisation null (the exact mean and
#' variance over all permutations, Cliff and Ord 1981) and returns its
#' one-sided p-value for positive autocorrelation (see [spatAutoCorParam()])
#' @param verbose be verbose
#' @returns spatial autocorrelation
#' @description Find spatial autocorrelation. Note that
#' \code{spatialAutoCorGlobal} will return values as a data.table instead of
#' appending information to the gobject.
#' \code{spatialAutoCorLocal} will append the results as a spatial enrichment
#' object by default. \cr
#' If providing external data using either the \code{node_values} and/or
#' \code{weight_matrix} params, the order of values provided should be the
#' same as the ordering of the columns and rows of the weight matrix.
NULL


# internals for spatial autocorrelation using terra
#' @keywords internal
.spat_autocor_terra_numeric <- function(x, w, method) {
    return(terra::autocor(x = x, w = w, method = method))
}

#' @keywords internal
.spat_autocor_terra_raster <- function(x, w, global = TRUE, method) {
    return(terra::autocor(x = x, w = w, global = global, method = method))
}





#' @describeIn spatialAutoCorGlobalLocal Global autocorrelation (single value returned)
#'
#' @param mc_nsim when \code{test_method = 'monte_carlo'} this is number of
#' simulations to perform
#' @param cor_name name to assign the results in global autocorrelation output
#' @param return_gobject (default = FALSE) whether to return results appended to
#' metadata in the giotto object or as a data.table
#' @details
#' \strong{Global Methods:}
#' \itemize{
#'   \item{\emph{Moran's I} 'moran'}
#'   \item{\emph{Geary's C} 'geary'}
#' }
#' @export
spatialAutoCorGlobal <- function(
        gobject = NULL,
        spat_unit = NULL,
        feat_type = NULL,
        feats = NULL,
        method = c("moran", "geary"),
        data_to_use = c("expression", "cell_meta"),
        expression_values = c("normalized", "scaled", "custom"),
        meta_cols = NULL,
        spatial_network_to_use = "kNN_network",
        wm_method = c("distance", "adjacency"),
        wm_name = "spat_weights",
        node_values = NULL,
        weight_matrix = NULL,
        test_method = c("none", "monte_carlo", "analytic"),
        mc_nsim = 99,
        cor_name = NULL,
        return_gobject = FALSE,
        verbose = TRUE) {
    # 0. determine inputs
    method <- match.arg(method, choices = c("moran", "geary"))
    test_method <- match.arg(test_method,
        choices = c("none", "monte_carlo", "analytic"))
    data_to_use <- match.arg(
        data_to_use,
        choices = c("expression", "cell_meta")
    )
    if (is.null(cor_name)) cor_name <- method
    if (!is.null(node_values)) {
        if (is.numeric(node_values)) {
            stop(wrap_txt('External "node_values" must be type numeric.',
                errWidth = TRUE
            ))
        }
    }

    use_ext_vals <- data.table::fifelse(
        !is.null(node_values),
        yes = TRUE, no = FALSE
    )
    use_sn <- data.table::fifelse(
        !is.null(weight_matrix),
        yes = FALSE, no = TRUE
    )

    use_expr <- data.table::fcase(
        isTRUE(use_ext_vals), FALSE,
        data_to_use != "expression", FALSE,
        default = TRUE
    )

    use_meta <- data.table::fcase(
        isTRUE(use_ext_vals), FALSE,
        data_to_use != "cell_meta", FALSE,
        default = TRUE
    )

    if (data_to_use == "cell_meta") {
        if (is.null(meta_cols)) {
            stop(wrap_txt(
                'If "data_to_use" is "cell_meta" then a character vector of
                cell metadata',
                'columns to use must be provided in "meta_cols"',
                errWidth = TRUE
            ))
        }
    }
    if (isTRUE(return_gobject)) {
        if (data_to_use == "cell_meta" | isTRUE(use_ext_vals)) {
            stop(wrap_txt(
                "Global spatial autocorrelations on cell_meta or external data
                should not",
                "be returned to the gobject.
                > Please set return_gobject = FALSE",
                errWidth = TRUE
            ))
        }
    }

    # 1. setup
    if (!is.null(gobject)) {
        spat_unit <- set_default_spat_unit(
            gobject = gobject,
            spat_unit = spat_unit
        )
        feat_type <- set_default_feat_type(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type
        )
    } else { # if null
        if (any(!use_ext_vals, use_sn, return_gobject)) {
            stop("gobject has not been provided")
        }
    }

    # select and format input
    data_list <- .evaluate_autocor_input(
        gobject = gobject,
        use_ext_vals = use_ext_vals,
        use_sn = use_sn,
        use_expr = use_expr,
        use_meta = use_meta,
        spat_unit = spat_unit,
        feat_type = feat_type,
        feats = feats,
        data_to_use = data_to_use,
        expression_values = expression_values,
        meta_cols = meta_cols,
        spatial_network_to_use = spatial_network_to_use,
        wm_method = wm_method,
        wm_name = wm_name,
        node_values = node_values,
        weight_matrix = weight_matrix,
        verbose = verbose
    )
    # unpack formatted data
    use_values <- data_list$use_values
    feats <- data_list$feats
    weight_matrix <- data_list$weight_matrix


    # 2. perform autocor
    if (test_method == "analytic") {
        ac <- .spat_autocor_weights(
            use_values = use_values, feats = feats,
            weight_matrix = weight_matrix, method = method
        )
        res_dt <- data.table::data.table(
            feat_ID = ac$feats, statistic = ac$statistic, p = ac$p.value
        )
        data.table::setnames(res_dt, c("statistic", "p"),
            c(cor_name, paste0(cor_name, "_analytic")))
    } else {
        res_dt <- .run_spat_autocor_global(
            use_values = use_values,
            feats = feats,
            weight_matrix = weight_matrix,
            method = method,
            test_method = test_method,
            mc_nsim = mc_nsim,
            cor_name = cor_name
        )
    }

    # return info
    if (isTRUE(return_gobject)) {
        if (isTRUE(verbose)) {
            wrap_msg(
                "Appending", method,
                "results to feature metadata: fDataDT()"
            )
        }
        gobject <- addFeatMetadata(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type,
            new_metadata = res_dt,
            by_column = TRUE,
            column_feat_ID = "feat_ID"
        )

        return(gobject)
    } else {
        return(res_dt)
    }
}


#' @describeIn spatialAutoCorGlobalLocal Local autocorrelation
#' (values generated for each spatial ID)
#'
#' @param enrich_name name to assign local autocorrelation spatial enrichment
#' results
#' @param return_gobject (default = FALSE) whether to return results appended to
#' @param output 'spatEnrObj' or 'data.table'
#' metadata in the giotto object or as a data.table
#' @details
#' \strong{Local Methods:}
#' \itemize{
#'   \item{\emph{Local Moran's I} 'moran'}
#'   \item{\emph{Getis-Ord Gi} 'Gi'}
#'   \item{\emph{Getis-Ord Gi*} 'Gi*' (equal weights)}
#'   \item{\emph{Local mean} 'mean': each cell's neighbour mean}
#' }
#' On a gobject's expression values and spatial network, these are computed
#' by \code{\link{localAutoCorParam}} (see \code{\link{runLocalAutoCor}},
#' which also returns z-scores and runs on disk-backed objects).
#' @export
spatialAutoCorLocal <- function(
        gobject = NULL,
        spat_unit = NULL,
        feat_type = NULL,
        feats = NULL,
        method = c("moran", "gi", "gi*", "mean"),
        data_to_use = c("expression", "cell_meta"),
        expression_values = c("normalized", "scaled", "custom"),
        meta_cols = NULL,
        spatial_network_to_use = "kNN_network",
        wm_method = c("distance", "adjacency"),
        wm_name = "spat_weights",
        node_values = NULL,
        weight_matrix = NULL,
        test_method = c("none"),
        # cor_name = NULL,
        enrich_name = NULL,
        return_gobject = TRUE,
        output = c("spatEnrObj", "data.table"),
        verbose = TRUE) {
    # 0. determine inputs
    method_select <- match.arg(
        method,
        choices = c("moran", "gi", "gi*", "mean")
    )
    data_to_use <- match.arg(
        data_to_use,
        choices = c("expression", "cell_meta")
    )
    output <- match.arg(output, choices = c("spatEnrObj", "data.table"))
    # if(is.null(cor_name)) cor_name = method

    if (method_select == "moran") {
        method <- "locmor"
    } else {
        method <- method_select
    }

    if (!is.null(node_values)) {
        if (is.numeric(node_values)) {
            stop(wrap_txt('External "node_values" must be type numeric',
                errWidth = TRUE
            ))
        }
    }


    use_ext_vals <- data.table::fifelse(
        !is.null(node_values),
        yes = TRUE, no = FALSE
    )
    use_sn <- data.table::fifelse(
        !is.null(weight_matrix),
        yes = FALSE, no = TRUE
    )

    use_expr <- data.table::fcase(
        isTRUE(use_ext_vals), FALSE,
        data_to_use != "expression", FALSE,
        default = TRUE
    )

    use_meta <- data.table::fcase(
        isTRUE(use_ext_vals), FALSE,
        data_to_use != "cell_meta", FALSE,
        default = TRUE
    )

    if (is.null(enrich_name)) { # name of spatEnrObj
        enrich_name <- data.table::fcase(
            isTRUE(use_ext_vals), method_select,
            data_to_use == "expression", paste0("expr_", method_select),
            data_to_use == "cell_meta", paste0("meta_", method_select),
            default = method_select
        )
    }



    # 1. setup
    if (!is.null(gobject)) {
        spat_unit <- set_default_spat_unit(
            gobject = gobject,
            spat_unit = spat_unit
        )
        feat_type <- set_default_feat_type(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type
        )
    } else { # if null
        if (any(!use_ext_vals, use_sn, return_gobject)) {
            stop("gobject has not been provided")
        }
    }


    if (isTRUE(use_expr) && isTRUE(use_sn) && !is.null(gobject)) {
        # on a gobject's expression and spatial network, every method runs
        # through the local family (localAutoCorParam): neighbours' weights
        # normalized per cell, as spdep; wm_method = "distance" weights them
        # by the network's inverse distance ("gi*" always uses equal weights)
        wm_method <- match.arg(wm_method, c("distance", "adjacency"))
        values <- match.arg(expression_values,
            c("normalized", "scaled", "custom"))
        weighted <- wm_method == "distance" && method_select != "gi*"
        if (method_select == "mean") {
            ex <- getExpression(gobject, values = values,
                spat_unit = spat_unit, feat_type = feat_type,
                output = "exprObj")
            x <- ex[]
            feats <- .local_autocor_feats(gobject, spat_unit, feat_type,
                feats, x)
            x <- x[feats, , drop = FALSE]
            net <- getSpatialNetwork(gobject, spat_unit = spat_unit,
                name = spatial_network_to_use, output = "spatialNetworkObj",
                verbose = FALSE)[]
            stat <- as.matrix(processData(x,
                spatialSmoothParam(smoothing = 1, weighted = weighted),
                network = net))
            provenance <- prov(ex)
        } else {
            res <- .local_autocor_run(gobject,
                localAutoCorParam(method_select, weighted = weighted),
                spat_unit, feat_type, feats, values, spatial_network_to_use,
                verbose)
            stat <- as.matrix(res$statistic)
            provenance <- attr(res, "provenance")
        }
        res_dt <- data.table::as.data.table(t(stat))
        res_dt[, "cell_ID" := colnames(stat)]
    } else {
        # select and format input
        data_list <- .evaluate_autocor_input(
            gobject = gobject,
            use_ext_vals = use_ext_vals,
            use_sn = use_sn,
            use_expr = use_expr,
            use_meta = use_meta,
            spat_unit = spat_unit,
            feat_type = feat_type,
            feats = feats,
            data_to_use = data_to_use,
            expression_values = expression_values,
            meta_cols = meta_cols,
            spatial_network_to_use = spatial_network_to_use,
            wm_method = wm_method,
            wm_name = wm_name,
            node_values = node_values,
            weight_matrix = weight_matrix,
            verbose = verbose
        )
        # unpack formatted input
        use_values <- data_list$use_values
        feats <- data_list$feats
        weight_matrix <- data_list$weight_matrix
        provenance <- data_list$provenance
        values <- data_list$expr_values
        IDs <- data_list$IDs

        # spatIDs to use when returning autocor results
        # Provide default spatIDs if missing
        if (is.null(IDs)) {
            IDs <- seq(nrow(use_values))
        }

        # 2. perform autocor
        res_dt <- .run_spat_autocor_local(
            use_values = use_values,
            feats = feats,
            weight_matrix = weight_matrix,
            method = method,
            test_method = test_method,
            IDs = IDs
        )
    }

    # create spatial enrichment object
    enr <- createSpatEnrObj(
        name = enrich_name,
        method = method_select,
        enrichment_data =res_dt,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = provenance,
        misc = if (use_expr) list(expr_values_used = values)
    )


    # return info
    if (isTRUE(return_gobject)) {
        if (isTRUE(verbose)) {
            wrap_msg("Attaching ", method_select,
                ' results as spatial enrichment: "',
                enrich_name, '"',
                sep = ""
            )
        }
        ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
        gobject <- setGiotto(gobject, enr)
        ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

        return(gobject)
    } else {
        if (output == "spatEnrObj") {
            return(enr)
        }
        if (output == "data.table") {
            return(res_dt)
        }
    }
}







#' .run_spat_autocor_global
#' @returns data.table
#' @keywords internal
.run_spat_autocor_global <- function(
        use_values,
        feats,
        weight_matrix,
        method,
        test_method,
        mc_nsim,
        cor_name) {
    # data.table vars
    cell_ID <- nsim <- NULL

    nfeats <- length(feats)
    if (test_method != "none") {
        step_size <- ceiling(nfeats / 100L)
    } else {
        step_size <- step_size <- ceiling(nfeats / 10L)
    }

    with_pbar({
        if (step_size > 1) {
            pb <- pbar(
                steps = nfeats / step_size
            )
        }
        res_list <- lapply_flex(
            seq_along(feats),
            # future.packages = c('terra', 'data.table'),
            function(feat_i) {
                feat <- feats[feat_i]
                if (inherits(use_values, "data.table")) {
                    feat_vals <- eval(call("[", use_values, j = as.name(feat)))
                } else {
                    feat_vals <- use_values[, feat]
                }


                spat_ac <- .spat_autocor_terra_numeric(
                    x = feat_vals,
                    w = weight_matrix,
                    method = method
                )


                # test
                if (test_method != "none") {
                    if (test_method == "monte_carlo") {
                        mc <- sapply(seq(mc_nsim), function(i) {
                            .spat_autocor_terra_numeric(
                                x = sample(feat_vals),
                                w = weight_matrix,
                                method = method
                            )
                        })
                        P <- 1 - sum((spat_ac > mc) / (nsim + 1))
                    }
                    if (test_method == "spdep") {
                        wrap_msg("spdep not yet implemented")
                    }
                }
                # increment progress
                if (exists("pb")) if (feat_i %% step_size == 0) pb()


                if (test_method == "none") {
                    return(data.table::data.table(feat, spat_ac))
                } else {
                    return(data.table::data.table(feat, spat_ac, P))
                }
            }
        )
    })
    res_dt <- do.call("rbind", res_list)
    if (test_method == "none") {
        colnames(res_dt) <- c("feat_ID", cor_name)
    } else {
        colnames(res_dt) <- c("feat_ID", cor_name, paste0(
            cor_name, "_", test_method
        ))
    }
    return(res_dt)
}

#' .run_spat_autocor_local
#' @returns data.table
#' @keywords internal
.run_spat_autocor_local <- function(
        use_values,
        feats,
        weight_matrix,
        method,
        test_method,
        IDs) {
    cell_ID <- NULL

    nfeats <- length(feats)
    if (test_method != "none") {
        step_size <- ceiling(nfeats / 100L)
    } else {
        step_size <- step_size <- ceiling(nfeats / 10L)
    }

    with_pbar({
        if (step_size > 1) {
            pb <- pbar(
                steps = nfeats / step_size
            )
        }
        res_list <- lapply_flex(
            seq_along(feats),
            # future.packages = c('terra', 'data.table'),
            function(feat_i) {
                feat <- feats[feat_i]
                if (inherits(use_values, "data.table")) {
                    feat_vals <- eval(call("[", use_values, j = as.name(feat)))
                } else {
                    feat_vals <- use_values[, feat]
                }

                spat_ac <- .spat_autocor_terra_numeric(
                    x = feat_vals,
                    w = weight_matrix,
                    method = method
                )

                # increment progress
                if (exists("pb")) if (feat_i %% step_size == 0) pb()


                out_dt <- data.table::data.table(spat_ac)
                colnames(out_dt) <- feat
                return(out_dt)
            }
        )
    })
    res_dt <- do.call("cbind", res_list)
    # append cell_ID column
    res_dt[, cell_ID := IDs]
    return(res_dt)
}



# Determine which information to retrieve and how to format the information
# Vars from upstream:
# use_sn - if true, extracts spatial network from gobject. Otherwise use
# externally provided info
# use_expr - if true, extracts expression information from gobject to use as
# node values
# use_meta - if true, extracts cell metadata information from gobject to use as
# node values
# use_ext_vals - directly use externally provided node value information

# Expected input:
# 1. source of data per spatial ID, whether that be expression information,
# cell metadata annotations, or external data
# 2. a spatial weight matrix for defining how important spatial interactions
# should
# be considered. This information can either be extracted spatial networks in
# the gobject with a pre-generated spatial weight matrix or generated during
# this call.

# Expected output:
# list of the following...
# 1. use_values - data per spatial ID. Formatted to be spatial ID (rows) by
# feats (cols)
# 2. feats - character vector of features in use_values to iterate through for
# autocor
# 3. weight_matrix - weight matrix (ordering checked to match with use_values
# if possible)
# 4, IDs - cell_IDs if available
# Some additional information about information used in specific workflows are
# also returned
.evaluate_autocor_input <- function(
        gobject,
        use_ext_vals,
        use_sn,
        use_expr,
        use_meta,
        spat_unit,
        feat_type,
        feats,
        data_to_use,
        expression_values,
        meta_cols,
        spatial_network_to_use,
        wm_method,
        wm_name,
        node_values,
        weight_matrix,
        verbose = TRUE) {
    cell_ID <- NULL

    # 1. Get spatial network to either get or generate a spatial weight matrix
    # End output is weight_matrix
    if (isTRUE(use_sn)) {
        # SPATNET==============================================================#
        sn <- getSpatialNetwork(
            gobject = gobject,
            spat_unit = spat_unit,
            name = spatial_network_to_use,
            output = "spatialNetworkObj"
        )
        weight_matrix <- slot(sn, "misc")$weight_matrix[[wm_name]]

        # if no weight_matrix already generated...
        if (is.null(weight_matrix)) {
            wm_method <- match.arg(
                wm_method,
                choices = c("distance", "adjacency")
            )
            if (isTRUE(verbose)) {
                wrap_msg(
                    "No spatial weight matrix found in selected spatial network
                    Generating", wm_method, "matrix from",
                    spatial_network_to_use
                )
            }
            weight_matrix <- createSpatialWeightMatrix(
                gobject = gobject,
                spat_unit = spat_unit,
                spatial_network_to_use = spatial_network_to_use,
                wm_name = wm_name,
                method = wm_method,
                return_gobject = FALSE,
                verbose = FALSE
            )
        }
        wm_colnames <- colnames(weight_matrix)
        # SPATNET==============================================================#
    }
    if (!isTRUE(use_sn)) {
        # EXTSPATNET===========================================================#
        if (!is.null(colnames(weight_matrix))) {
            wm_colnames <- colnames(weight_matrix)
            if (isTRUE(verbose)) {
                wrap_msg(
                    "colnames of externally provided weight matrix will be
                    matched to"
                )
            }
        }
        # EXTSPATNET===========================================================#
    }


    # 2. Get and format node values for use with autocorrelation function.
    # End outputs are:
    #  - use_values for a spatID (rows) by features (cols) table or matrix
    #  - feats the names of selected features to use that will be iterated
    # through downstream
    if (isTRUE(use_expr)) {
        # EXPR=================================================================#
        values <- match.arg(
            expression_values,
            unique(c("normalized", "scaled", "custom", expression_values))
        )
        use_values <- getExpression(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type,
            values = values,
            output = "matrix"
        )
        use_values <- t_flex(use_values)

        # ensure identical ordering with giotto weight matrix
        if (exists("wm_colnames")) use_values <- use_values[wm_colnames, ]

        if (is.null(feats)) feats <- colnames(use_values)
        IDs <- rownames(use_values)
        # EXPR=================================================================#
    }
    if (isTRUE(use_meta)) {
        # META=================================================================#
        if (is.null(meta_cols)) {
            stop(wrap_txt("Metadata columns to autocorrelate must be given",
                errWidth = TRUE
            ))
        }
        use_values <- getCellMetadata(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type,
            output = "data.table",
            copy_obj = TRUE
        )

        # ensure identical ordering with giotto weight matrix
        if (exists("wm_colnames")) {
            new_order <- data.table::chmatch(wm_colnames, use_values$cell_ID)
            GiottoUtils::dt_set_row_order(use_values, new_order)
        }

        feats <- meta_cols
        IDs <- use_values[, cell_ID]
        # META=================================================================#
    }
    if (isTRUE(use_ext_vals)) {
        # EXTDATA==============================================================#
        use_values <- data.table::as.data.table(values = node_values)

        feats <- "values"
        # EXTDATA==============================================================#
    }


    # 3. general formatting and checking
    ## weight matrix type
    if (!inherits(weight_matrix, c("Matrix", "matrix", "listw", "nb"))) {
        stop(wrap_txt("weight_matrix must be a matrix, Matrix, or listw",
            errWidth = TRUE
        ))
    }

    ## check if weight matrix dimensions match use_values
    if ((nrow(use_values) != ncol(weight_matrix)) |
        (nrow(use_values) != nrow(weight_matrix))) {
        stop(wrap_txt("Number of values to correlate do not match number of
                    weight matrix entries",
            errWidth = TRUE
        ))
    }


    # return formatted values
    # provenance included if available
    return(list(
        use_values = use_values,
        feats = feats,
        weight_matrix = weight_matrix,
        # method specific items:
        expr_values = if (use_expr) values else NULL,
        provenance = if (use_sn) prov(sn) else NULL,
        IDs = if (use_expr | use_meta) IDs else NULL
    ))
}









# * ####
## spatial deconvolution functions ####


#' @title Estimate cell type proportions with spatialDWLS
#' @description Estimate what fraction of each spatial position is made up of
#' each cell type, given a mean-expression reference from single-cell data.
#' Unlike the enrichment methods, which return unbounded scores, this returns a
#' composition: the values for a position sum to one.
#' @inheritParams signature_analysis_params
#' @inheritParams deconvolution_params
#' @param na_as_zero logical. Positions with no signal on the signature
#' features cannot be solved and are `NA` by default; `TRUE` returns them as
#' 0 instead.
#' @param BPPARAM a `BiocParallelParam` used for the per-position solves.
#' `NULL` (default) uses `getOption("giotto.bpparam")` when that is a parallel
#' param and runs serially otherwise.
#' @returns giotto object or deconvolution results
#' @details
#' The work is done by [analyzeData()] with a [deconvParam()], dispatched on
#' the expression object, so a disk-backed expression store can supply its
#' own streaming implementation.
#' @md
#' @family spatial deconvolution
#' @seealso \url{https://github.com/dtsoucas/DWLS} for the \emph{DWLS} bulk
#' deconvolution method, and \doi{10.1186/s13059-021-02362-7} for
#' \emph{spatialDWLS}, the spatial implementation used here.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' x <- findMarkers_one_vs_all(g,
#'     cluster_column = "leiden_clus", min_feats = 20
#' )
#' sign_gene <- x$feats
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 8, mean = 10),
#'     nrow = length(sign_gene)
#' )
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- paste0("celltype_", unique(x$cluster))
#'
#' runDWLSDeconv(gobject = g, sign_matrix = sign_matrix)
#' @export
runDWLSDeconv <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        expression_values = c("normalized"),
        logbase = 2,
        cluster_column = "leiden_clus",
        sign_matrix,
        n_cell = 50,
        cutoff = 2,
        name = NULL,
        return_gobject = TRUE,
        na_as_zero = FALSE,
        BPPARAM = NULL) {
    if (is.null(name)) name <- "DWLS"

    spat_unit <- set_default_spat_unit(
        gobject = gobject,
        spat_unit = spat_unit
    )
    feat_type <- set_default_feat_type(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type
    )
    values <- match.arg(
        expression_values,
        unique(c("normalized", "scaled", "custom", expression_values))
    )

    # Keyed by cell_ID rather than handed over positionally: expression and
    # metadata come from independent accessors and need not share an order.
    cell_metadata <- pDataDT(gobject,
        spat_unit = spat_unit,
        feat_type = feat_type
    )
    if (!cluster_column %in% colnames(cell_metadata)) {
        stop("cluster column not found")
    }
    clusters <- stats::setNames(
        cell_metadata[[cluster_column]], cell_metadata$cell_ID
    )

    param <- deconvParam("DWLS",
        logbase = logbase,
        n_cell = n_cell,
        cutoff = cutoff,
        na_as_zero = na_as_zero,
        BPPARAM = BPPARAM
    )
    misc <- list(
        expr_values_used = expression_values,
        logbase = logbase,
        cluster_column_used = cluster_column,
        number_of_cells_per_spot = n_cell,
        used_cut_off = cutoff
    )

    expr_values <- getExpression(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type,
        values = values,
        output = "exprObj"
    )

    # Dispatched on the expression object: a disk-backed store arrives intact
    # and routes to its own streaming method.
    res <- analyzeData(
        x = expr_values[], param = param,
        sign_matrix = sign_matrix, cell_clusters = clusters
    )

    enrObj <- createSpatEnrObj(
        name = name,
        method = "DWLS",
        enrichment_data = res,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = expr_values@provenance,
        misc = misc
    )

    if (!isTRUE(return_gobject)) {
        return(enrObj)
    }

    spenr_names <- objManifest(gobject, slots = "spatial_enrichment",
        spat_unit = spat_unit, feat_type = feat_type,
        output = "data.table")$name
    if (name %in% spenr_names) {
        cat(name, " has already been used, will be overwritten")
    }

    parameters_list <- gobject@parameters
    update_name <- paste0(length(parameters_list), "_spatial_deconvolution")
    parameters_list[[update_name]] <- c(
        "method used" = "DWLS",
        "deconvolution name" = name,
        "expression values" = expression_values,
        "logbase" = logbase,
        "cluster column used" = cluster_column,
        "number of cells per spot" = n_cell,
        "used cut off" = cutoff
    )
    gobject@parameters <- parameters_list

    setGiotto(gobject, enrObj)
}



#' @title Cell type deconvolution, any method
#' @name runSpatialDeconv
#' @description Estimate cell type proportions per spatial position,
#' dispatching to one of the deconvolution methods. A thin router: every
#' argument is forwarded to the chosen method.
#' @inheritParams signature_analysis_params
#' @inheritParams deconvolution_params
#' @inheritParams runDWLSDeconv
#' @param deconv_method method to use for deconvolution
#' @returns giotto object or deconvolution results
#' @md
#' @family spatial deconvolution
#' @seealso \code{\link{runDWLSDeconv}}
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' x <- findMarkers_one_vs_all(g,
#'     cluster_column = "leiden_clus", min_feats = 20
#' )
#' sign_gene <- x$feats
#'
#' sign_matrix <- matrix(rnorm(length(sign_gene) * 8, mean = 10),
#'     nrow = length(sign_gene)
#' )
#' rownames(sign_matrix) <- sign_gene
#' colnames(sign_matrix) <- paste0("celltype_", unique(x$cluster))
#'
#' runSpatialDeconv(gobject = g, sign_matrix = sign_matrix)
#' @export
runSpatialDeconv <- function(
        gobject,
        spat_unit = NULL,
        feat_type = NULL,
        deconv_method = c("DWLS"),
        expression_values = c("normalized"),
        logbase = 2,
        cluster_column = "leiden_clus",
        sign_matrix,
        n_cell = 50,
        cutoff = 2,
        name = NULL,
        return_gobject = TRUE,
        na_as_zero = FALSE,
        BPPARAM = NULL) {
    deconv_method <- match.arg(deconv_method, choices = c("DWLS"))


    if (deconv_method == "DWLS") {
        results <- runDWLSDeconv(
            gobject = gobject,
            spat_unit = spat_unit,
            feat_type = feat_type,
            expression_values = expression_values,
            logbase = logbase,
            cluster_column = cluster_column,
            sign_matrix = sign_matrix,
            n_cell = n_cell,
            cutoff = cutoff,
            name = name,
            return_gobject = return_gobject,
            na_as_zero = na_as_zero,
            BPPARAM = BPPARAM
        )
    }

    return(results)
}
