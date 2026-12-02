## CLASS ####
# ------- ###

setClass(
    "StereoSeqReader",
    slots = list(
        stereoseq_dir = "character",
        type = "character",      # "bin" or "cell"
        bin_size = "character",  # e.g. "bin100" (only used when type = "bin")
        gene_column = "character",
        negative_y = "logical",
        gef_type = "character",  # which .gef to use (see .stereoseq_find_gef)
        calls = "list",
        paths = "list"
    ),
    prototype = list(
        type = "bin",
        bin_size = "bin100",
        gene_column = "geneName",
        negative_y = TRUE,
        gef_type = "tissue",
        calls = list(),
        paths = list()
    )
)


# * show ####
setMethod("show", signature("StereoSeqReader"), function(object) {
    cat(sprintf("Giotto <%s>\n", class(object)))
    print_slots <- c(
        "dir", "type", "bin_size", "gene_column", "negative_y", "gef_type", "funs"
    )
    pre <- sprintf("%s :", format(print_slots))
    names(pre) <- print_slots

    # dir
    d <- object@stereoseq_dir
    if (length(d) > 0L) {
        d <- GiottoUtils::str_abbreviate(d)
        cat(pre["dir"], d, "\n")
    } else {
        cat(pre["dir"], "\n")
    }

    # type
    cat(pre["type"], object@type, "\n")

    # bin_size (only relevant for bin type)
    if (object@type == "bin") {
        cat(pre["bin_size"], object@bin_size, "\n")
    }

    # gene_column
    cat(pre["gene_column"], object@gene_column, "\n")

    # negative_y
    cat(pre["negative_y"], object@negative_y, "\n")

    # gef_type
    cat(pre["gef_type"], object@gef_type, "\n")

    # funs
    .reader_fun_prints(x = object, pre = pre["funs"])
})

# * print ####
setMethod("print", signature("StereoSeqReader"), function(x, ...) show(x))



#' @title Import a Stereo-seq assay
#' @name importStereoSeq
#' @description Giotto import functionalities for Stereo-seq datasets. This
#' function generates a `StereoSeqReader` instance with convenient reader
#' functions for loading individual pieces of Stereo-seq data into
#' Giotto-compatible representations when the param `stereoseq_dir` is provided.
#' A function that creates the full `giotto` object is also available. These
#' functions should have all param values provided as defaults, but can be
#' flexibly modified to look in alternative directories or paths.
#' @param stereoseq_dir filepath to the Stereo-seq `outs` directory, with
#'   `feature_expression/` and `image/` subdirectories, or to a folder holding
#'   the GEF and registered image files directly (as downloaded from STOmics).
#' @param type character. One of `"bin"` (square bin, default) or `"cell"`
#'   (cell bin / cellbin).
#' @param bin_size character. Bin size level to load when `type = "bin"`.
#'   One of `"bin1"`, `"bin5"`, `"bin10"`, `"bin20"`, `"bin50"`,
#'   `"bin100"`, `"bin150"`, `"bin200"`. Default is `"bin100"`. List
#'   available bins in your sample with
#'   `rhdf5::h5ls("path/to/*.tissue.gef")`.
#' @param gene_column character. Which column to use as feature identifiers.
#'   One of `"geneName"` (default) or `"geneID"`.
#' @param negative_y logical. Map data to negative y spatial values (default
#'   `TRUE`). Origin is placed at the upper-left instead of lower-left.
#' @param backend (optional) a `gsource`-inheriting project backend (typically
#' produced by `GiottoDisk::sourceCreate()`). When provided, creates the
#' `giotto` object as a managed on-disk project.
#' @details Loading functions are generated after `stereoseq_dir` is set.
#' @returns `StereoSeqReader` object, or `StereoSeqDiskReader` when `backend`
#' is set
#' @examples
#' \dontrun{
#' # Create a StereoSeqReader
#' reader <- importStereoSeq(
#'     stereoseq_dir = "path/to/outs",
#'     type = "bin",
#'     bin_size = "bin100"
#' )
#'
#' # Load expression or spatial locations individually
#' expr   <- reader$load_expression()
#' sl     <- reader$load_spatlocs()
#' img    <- reader$load_image()
#'
#' # Create a full giotto object
#' g <- reader$create_gobject()
#'
#' # Change bin size and recreate
#' reader$bin_size <- "bin50"
#' g <- reader$create_gobject()
#' }
#' @export
importStereoSeq <- function(
    stereoseq_dir = NULL,
    type = c("bin", "cell"),
    bin_size = "bin100",
    gene_column = c("geneName", "geneID"),
    negative_y = TRUE,
    gef_type = NULL,
    backend = NULL) {

    type <- match.arg(type, c("bin", "cell"))
    gene_column <- match.arg(gene_column, c("geneName", "geneID"))

    # default gef_type by type if not provided. Resolved ahead of the backend
    # branch so the in-mem and disk readers are handed the same file choice --
    # importStereoSeqDisk() has its own default and they used to disagree for
    # type = "cell".
    if (is.null(gef_type)) {
        gef_type <- if (type == "bin") "tissue" else "adjusted_cellbin"
    }

    if (!is.null(backend)) {
        package_check(
            "GiottoDisk",
            repository = "github:giotto-suite/GiottoDisk"
        )
        return(GiottoDisk::importStereoSeqDisk(
            stereoseq_dir = stereoseq_dir,
            backend = backend,
            type = type,
            bin_size = bin_size,
            gene_column = gene_column,
            negative_y = negative_y,
            gef_type = gef_type
        ))
    }

    a <- list(Class = "StereoSeqReader")

    if (!is.null(stereoseq_dir)) {
        a$stereoseq_dir <- stereoseq_dir
    }

    a$type <- type
    a$bin_size <- bin_size
    a$gene_column <- gene_column
    a$negative_y  <- as.logical(negative_y)
    a$gef_type <- gef_type

    do.call(new, args = a)
}

#' @rdname importStereoSeq
#' @param x `StereoSeqReader`
#' @param ... additional params to pass
#' @export
setMethod("plot", signature("StereoSeqReader", "missing"),
    function(x, ...) {
    sl <- x$load_spatlocs()
    plot(hull(sl), ...)
})


# * init ####
setMethod("initialize", signature("StereoSeqReader"), function(.Object,
    stereoseq_dir,
    type,
    bin_size,
    gene_column,
    negative_y,
    gef_type) {

    # provided params (if any) -------------------------------------------- #
    if (!missing(stereoseq_dir)) {
        checkmate::assert_directory_exists(stereoseq_dir)
        .Object@stereoseq_dir <- stereoseq_dir
    }
    if (!missing(type)) {
        .Object@type <- type
    }
    if (!missing(bin_size)) {
        .Object@bin_size <- bin_size
    }
    if (!missing(gene_column)) {
        .Object@gene_column <- gene_column
    }
    if (!missing(negative_y)) {
        .Object@negative_y <- negative_y
    }
    if (!missing(gef_type)) {
        .Object@gef_type <- gef_type
    }

    # NULL case: return early if no path given
    if (length(.Object@stereoseq_dir) == 0) {
        return(.Object)
    }

    # validate settings --------------------------------------------------- #
    type        <- .Object@type
    bin_size    <- .Object@bin_size
    gene_column <- .Object@gene_column
    gef_type    <- .Object@gef_type

    if (!type %in% c("bin", "cell")) {
        stop("[StereoSeq] `$type` must be \"bin\" or \"cell\"\n", call. = FALSE)
    }

    .bin_size_options <- c("bin1", "bin5", "bin10", "bin20",
                           "bin50", "bin100", "bin150", "bin200")
    if (type == "bin" && !bin_size %in% .bin_size_options) {
        stop(sprintf("[StereoSeq] `$bin_size` must be one of: %s\n",
            toString(.bin_size_options)), call. = FALSE)
    }

    if (!gene_column %in% c("geneName", "geneID")) {
        stop(
            "[StereoSeq] `$gene_column` must be \"geneName\" or \"geneID\"\n",
            call. = FALSE
        )
    }

    .bin_gef_types  <- c("tissue", "full", "raw")
    .cell_gef_types <- c("adjusted_cellbin", "cellbin")
    .valid_gef_types <- if (type == "bin") .bin_gef_types else .cell_gef_types
    if (!gef_type %in% .valid_gef_types) {
        stop(sprintf(
            "[StereoSeq] `$gef_type` for type=\"%s\" must be one of: %s\n",
            type, toString(.valid_gef_types)
        ), call. = FALSE)
    }

    # detect paths -------------------------------------------------------- #
    # Stored on @paths so subclass init frames (e.g. StereoSeqDiskReader)
    # can list2env() them in for their own closures without re-running
    # detection (`.stereoseq_find_gef` is not exported).
    .Object@paths <- .stereoseq_detect_paths(
        .Object@stereoseq_dir, type = type, gef_type = gef_type
    )
    list2env(.Object@paths, envir = environment())

    spat_unit <- if (type == "bin") bin_size else "cell"

    # setup closures ------------------------------------------------------ #

    ## expression load call
    expression_fun <- function(
        path        = gef_path,
        type        = .Object@type,
        bin_size    = .Object@bin_size,
        gene_column = .Object@gene_column,
        spat_unit   = if (.Object@type == "bin") .Object@bin_size else "cell",
        verbose     = NULL) {
        .stereoseq_expression(
            path        = path,
            type        = type,
            bin_size    = bin_size,
            gene_column = gene_column,
            spat_unit   = spat_unit,
            verbose     = verbose
        )
    }
    .Object@calls$load_expression <- expression_fun

    ## spatlocs load call
    spatlocs_fun <- function(
        path        = gef_path,
        type        = .Object@type,
        bin_size    = .Object@bin_size,
        gene_column = .Object@gene_column,
        negative_y  = .Object@negative_y,
        spat_unit   = if (.Object@type == "bin") .Object@bin_size else "cell",
        verbose     = NULL) {
        .stereoseq_spatlocs(
            path        = path,
            type        = type,
            bin_size    = bin_size,
            gene_column = gene_column,
            negative_y  = negative_y,
            spat_unit   = spat_unit,
            verbose     = verbose
        )
    }
    .Object@calls$load_spatlocs <- spatlocs_fun

    ## image load call
    load_image_fun <- function(
        path       = image_dir,
        negative_y = .Object@negative_y,
        verbose    = NULL) {
        .stereoseq_image(path = path, negative_y = negative_y, verbose = verbose)
    }
    .Object@calls$load_image <- load_image_fun

    ## mask load call
    .default_mask_path <- mask_path
    load_mask_fun <- function(
        path       = .default_mask_path,
        negative_y = .Object@negative_y,
        verbose    = NULL) {
        .stereoseq_mask(path = path, negative_y = negative_y, verbose = verbose)
    }
    .Object@calls$load_mask <- load_mask_fun

    ## binpoints load call — always reads geneExp/bin1 from a bin GEF
    ## (tissue.gef for bin readers; auto-detected tissue/full GEF for cell readers)
    .default_bin1_path <- bin1_gef_path
    binpoints_fun <- function(
        path        = .default_bin1_path,
        gene_column = .Object@gene_column,
        negative_y  = .Object@negative_y,
        spat_unit   = if (.Object@type == "bin") .Object@bin_size else "cell",
        verbose     = NULL) {
        if (is.null(path)) {
            stop(
                "[StereoSeq] No bin GEF found for bin1 binpoints. ",
                "Provide `path` explicitly or ensure a *.tissue.gef or *.gef ",
                "is present in feature_expression/ or the data directory.",
                call. = FALSE
            )
        }
        .stereoseq_binpoints(
            path        = path,
            gene_column = gene_column,
            negative_y  = negative_y,
            spat_unit   = spat_unit,
            verbose     = verbose
        )
    }
    .Object@calls$load_binpoints <- binpoints_fun

    ## transcripts load call: bin1 spots of a bin GEF as giottoPoints
    transcripts_fun <- function(
        path        = .default_bin1_path,
        gene_column = .Object@gene_column,
        negative_y  = .Object@negative_y,
        verbose     = NULL) {
        if (is.null(path)) {
            stop(
                "[StereoSeq] No bin GEF found for bin1 transcripts. ",
                "Provide `path` explicitly or ensure a *.tissue.gef or *.gef ",
                "is present in feature_expression/ or the data directory.",
                call. = FALSE
            )
        }
        .stereoseq_transcripts(
            path        = path,
            gene_column = gene_column,
            negative_y  = negative_y,
            verbose     = verbose
        )
    }
    .Object@calls$load_transcripts <- transcripts_fun

    ## polygons load call (cell type only — from cellBorder in the GEF)
    if (type == "cell") {
        load_polygons_fun <- function(
            path       = gef_path,
            negative_y = .Object@negative_y,
            verbose    = NULL) {
            .stereoseq_polygons(
                path       = path,
                negative_y = negative_y,
                verbose    = verbose
            )
        }
        .Object@calls$load_polygons <- load_polygons_fun
    }

    ## create gobject call
    # Capture paths under different names to avoid recursive default arg error
    # (parameter name == captured variable name causes circular reference in R)
    .default_gef_path   <- gef_path
    .default_bin1_path2 <- bin1_gef_path
    .default_image_dir  <- image_dir
    .default_mask_path2 <- mask_path

    gobject_fun <- function(
        load_expression = TRUE,
        load_spatlocs   = TRUE,
        load_binpoints  = FALSE,
        load_transcripts = FALSE,
        load_image      = TRUE,
        load_mask       = TRUE,
        load_polygons   = (.Object@type == "cell"),
        type            = .Object@type,
        bin_size        = .Object@bin_size,
        gene_column     = .Object@gene_column,
        negative_y      = .Object@negative_y,
        gef_path        = .default_gef_path,
        bin1_path       = .default_bin1_path2,
        image_path      = .default_image_dir,
        mask_path       = .default_mask_path2,
        instructions    = NULL,
        verbose         = NULL) {

        spat_unit <- if (type == "bin") bin_size else "cell"

        if (isTRUE(load_binpoints) && isTRUE(load_transcripts)) {
            stop("[StereoSeq] `load_binpoints` and `load_transcripts` both ",
                "set the \"rna\" points; choose one.", call. = FALSE)
        }

        # spatLocsObj requires expression (or polygons) to be present first.
        # When only using binpoints, spatial info is embedded in the GBP itself.
        if (load_spatlocs && !load_expression) {
            vmsg(.v = verbose,
                "[StereoSeq] load_spatlocs = TRUE ignored: requires",
                "load_expression = TRUE. Spatial coordinates are embedded",
                "inside the giottoBinPoints object.")
            load_spatlocs <- FALSE
        }

        expr_obj <- sl <- gbp <- gpoints <- NULL

        if (load_expression || load_spatlocs) {
            # read gef once for the requested bin/cell resolution data.
            # "binpoints" is handled separately below (always bin1).
            what_needed <- character(0)
            if (load_expression) what_needed <- c(what_needed, "expression")
            if (load_spatlocs)   what_needed <- c(what_needed, "spatlocs")

            gef_data <- .stereoseq_read_gef(
                path     = gef_path,
                type     = type,
                bin_size = bin_size,
                what     = what_needed,
                verbose  = verbose
            )

            # For bin type, pre-compute unique (x,y) bin positions once so that
            # build_expression and build_spatlocs can reuse them without each
            # running their own unique() pass.
            if (type == "bin" && !is.null(gef_data$exprDT)) {
                b <- unique(gef_data$exprDT[, c("x", "y")], by = c("x", "y"))
                b[, bin_ID := .I]
                gef_data$bins <- b
            }

            if (load_expression) {
                expr_obj <- .stereoseq_build_expression(
                    gef_data    = gef_data,
                    type        = type,
                    gene_column = gene_column,
                    spat_unit   = spat_unit,
                    verbose     = verbose
                )
            }

            if (load_spatlocs) {
                sl <- .stereoseq_build_spatlocs(
                    gef_data   = gef_data,
                    type       = type,
                    negative_y = negative_y,
                    spat_unit  = spat_unit,
                    bin_size   = bin_size,
                    verbose    = verbose
                )
            }
        }

        if (load_binpoints) {
            # bin1 is always the source — reads from a bin GEF regardless of
            # reader type (bin_size / cell).  bin1_path is pre-resolved to
            # tissue.gef (or full.gef) even for cell readers.
            if (is.null(bin1_path)) {
                stop(
                    "[StereoSeq] No bin GEF found for bin1 binpoints. ",
                    "Provide `bin1_path` explicitly or ensure a *.tissue.gef ",
                    "or *.gef is present in feature_expression/ or the data directory.",
                    call. = FALSE
                )
            }
            gbp <- .stereoseq_binpoints(
                path        = bin1_path,
                gene_column = gene_column,
                negative_y  = negative_y,
                spat_unit   = spat_unit,
                verbose     = verbose
            )
        }

        if (load_transcripts) {
            if (is.null(bin1_path)) {
                stop(
                    "[StereoSeq] No bin GEF found for bin1 transcripts. ",
                    "Provide `bin1_path` explicitly or ensure a *.tissue.gef ",
                    "or *.gef is present in feature_expression/ or the data directory.",
                    call. = FALSE
                )
            }
            gpoints <- .stereoseq_transcripts(
                path        = bin1_path,
                gene_column = gene_column,
                negative_y  = negative_y,
                verbose     = verbose
            )
        }

        gimg <- NULL
        if (load_image) {
            gimg <- .stereoseq_image(
                path       = image_path,
                negative_y = negative_y,
                verbose    = verbose
            )
        }

        gpoly <- NULL
        if (type == "cell" && load_polygons) {
            # fast vectorized polygon reconstruction from cellBorder in the GEF
            gpoly <- .stereoseq_polygons(
                path       = gef_path,
                negative_y = negative_y,
                verbose    = verbose
            )
        } else if (load_mask) {
            if (is.null(mask_path)) {
                warning(
                    "[StereoSeq] No mask file found. Skipping mask polygons.",
                    call. = FALSE
                )
            } else {
                gpoly <- .stereoseq_mask(
                    path       = mask_path,
                    negative_y = negative_y,
                    verbose    = verbose
                )
            }
        }

        # assemble giotto
        vmsg(.v = verbose, "assembling object ...")
        g <- giotto(instructions = instructions)
        if (!is.null(expr_obj)) {
            g <- setGiotto(g, expr_obj, verbose = verbose)
        }
        if (!is.null(sl)) {
            g <- setGiotto(g, sl, verbose = verbose)
        }
        if (type == "bin" && !is.null(expr_obj) && !is.null(gef_data$bins)) {
            g <- addCellMetadata(g, spat_unit = spat_unit, feat_type = "rna",
                new_metadata = .stereoseq_bin_grid(gef_data$bins, bin_size),
                by_column = TRUE, column_cell_ID = "cell_ID")
        }
        if (!is.null(gbp)) {
            g <- setGiotto(g, gbp, verbose = verbose)
        }
        if (!is.null(gpoints)) {
            g <- setGiotto(g, gpoints, verbose = verbose)
        }
        if (!is.null(gimg)) {
            g <- setGiotto(g, gimg, verbose = verbose)
        }
        if (!is.null(gpoly)) {
            g <- setGiotto(g, gpoly, verbose = verbose)
        }
        gc(verbose = FALSE)
        g
    }
    .Object@calls$create_gobject <- gobject_fun

    return(.Object)
})


# * access ####

.stereoseq_editable_slots <- c(
    "stereoseq_dir", "type", "bin_size", "gene_column", "negative_y", "gef_type"
)

#' @export
setMethod("$", signature("StereoSeqReader"), function(x, name) {
    if (name %in% .stereoseq_editable_slots) {
        return(methods::slot(x, name))
    }
    return(x@calls[[name]])
})

#' @export
setMethod("$<-", signature("StereoSeqReader"), function(x, name, value) {
    if (!name %in% .stereoseq_editable_slots) {
        stop(sprintf(
            "Only items in '%s' can be set",
            toString(.stereoseq_editable_slots)
        ))
    }
    methods::slot(x, name) <- value
    return(initialize(x))
})

#' @export
.DollarNames.StereoSeqReader <- function(x, pattern) {
    dn <- .stereoseq_editable_slots
    if (length(methods::slot(x, "calls")) > 0) {
        dn <- c(dn, paste0(names(methods::slot(x, "calls")), "()"))
    }
    return(dn)
}



# MODULAR ####
# ---------- #

## paths ####

# Detect Stereo-seq file paths within a directory. Returns a named
# list of resolved paths (image_dir, gef_path, bin1_gef_path).
# Callers (the reader's initialize and disk-subclass init frames)
# typically `list2env(paths, envir = environment())` into the frame
# whose closures reference these names via default-arg expressions.
.stereoseq_detect_paths <- function(stereoseq_dir, type, gef_type) {
    if (length(stereoseq_dir) == 0L) return(list())
    image_dir <- .stereoseq_subdir(stereoseq_dir, "image")
    gef_path  <- .stereoseq_find_gef(stereoseq_dir, gef_type)
    # bin1 data for giottoBinPoints always lives in a bin GEF (not
    # cellbin). For cell readers, find the tissue GEF separately;
    # fall back to full GEF.
    bin1_gef_path <- if (type == "bin") {
        gef_path
    } else {
        tryCatch(
            .stereoseq_find_gef(stereoseq_dir, "tissue"),
            error = function(e) tryCatch(
                .stereoseq_find_gef(stereoseq_dir, "full"),
                error = function(e2) NULL
            )
        )
    }
    list(
        image_dir     = image_dir,
        gef_path      = gef_path,
        bin1_gef_path = bin1_gef_path,
        mask_path     = .stereoseq_find_mask(stereoseq_dir)
    )
}


# Classify a .gef filename into one of five canonical types.
# Patterns are checked most-specific first to handle nested suffixes.
.stereoseq_classify_gef <- function(filename) {
    if (grepl("\\.tissue\\.gef$",            filename)) return("tissue")
    if (grepl("\\.adjusted\\.cellbin\\.gef$", filename)) return("adjusted_cellbin")
    if (grepl("\\.cellbin\\.gef$",            filename)) return("cellbin")
    if (grepl("\\.raw\\.gef$",               filename)) return("raw")
    if (grepl("\\.gef$",                     filename)) return("full")
    NA_character_
}

# A SAW `outs/` directory keeps its files in `feature_expression/` and
# `image/`; a download from the STOmics demo site has them all in one folder.
# Use the subdirectory when it exists, else the folder itself.
.stereoseq_subdir <- function(path, sub) {
    d <- file.path(path, sub)
    if (dir.exists(d)) d else path
}

# Find a .gef file of the requested type under path/feature_expression/, or
# in path itself.
# gef_type: "tissue" | "full" | "raw" (bin) or "adjusted_cellbin" | "cellbin" (cell)
.stereoseq_find_gef <- function(path, gef_type) {
    if (!dir.exists(path)) {
        stop(sprintf("[StereoSeq] directory not found: %s", path),
            call. = FALSE)
    }
    feat_dir <- .stereoseq_subdir(path, "feature_expression")
    files <- list.files(feat_dir)
    gef_files <- files[grepl("\\.gef$", files)]
    types <- vapply(gef_files, .stereoseq_classify_gef, character(1L))
    hit   <- gef_files[types == gef_type]
    if (length(hit) == 0L) {
        stop(sprintf(
            "[StereoSeq] No gef_type=\"%s\" file found in %s",
            gef_type, feat_dir
        ), call. = FALSE)
    }
    file.path(feat_dir, hit[[1L]])
}

# Find *_HE_mask.tif (exact, not the _edm_dis_ variant) under path/image/, or
# in path itself
.stereoseq_find_mask <- function(path) {
    img_dir <- .stereoseq_subdir(path, "image")
    if (!dir.exists(img_dir)) return(NULL)
    files <- list.files(img_dir)
    # match *_HE_mask.tif but NOT *_HE_mask_edm_dis_*.tif
    hit <- files[grep("_HE_mask\\.tif$", files)]
    if (length(hit) == 0L) return(NULL)
    file.path(img_dir, hit[[1L]])
}

# Read a .gef file and return raw data as a named list.
# `what` controls which sub-datasets are loaded:
#   "expression" — expression counts + gene names at bin_size resolution
#   "spatlocs"   — spatial coordinates only:
#                    bin type : reads the expression dataset (x,y live there)
#                               but skips the gene table
#                    cell type: reads only the small `cell` table (id, x, y)
#   "binpoints"  — bin1 expression + coordinates (bin type only); always reads
#                  geneExp/bin1 regardless of bin_size
.stereoseq_read_gef <- function(path, type, bin_size,
                                 what = c("expression", "spatlocs"),
                                 verbose = NULL) {
    package_check(pkg_name = "rhdf5", repository = "Bioc")
    gene_idx <- NULL  # data.table var

    need_expr <- "expression" %in% what
    need_spat <- "spatlocs"   %in% what
    need_bp   <- "binpoints"  %in% what  # bin1 data for giottoBinPoints

    if (type == "bin") {
        vmsg(.v = verbose, "Reading bin gef file...")
        # bin spatial coordinates live inside the expression compound dataset,
        # so it must be read for either purpose
        exprDT <- geneDT <- bin1DT <- bin1GeneDT <- NULL
        if (need_expr || need_spat) {
            exprDT <- data.table::setDT(rhdf5::h5read(
                file = path,
                name = paste0("geneExp/", bin_size, "/expression")
            ))
            if (need_expr) {
                geneDT <- data.table::setDT(rhdf5::h5read(
                    file = path,
                    name = paste0("geneExp/", bin_size, "/gene")
                ))
                exprDT[, gene_idx := rep(seq_len(nrow(geneDT)), geneDT$count)]
            }
        }
        if (need_bp) {
            vmsg(.v = verbose, "Reading bin1 data for binpoints...")
            bin1DT <- data.table::setDT(rhdf5::h5read(
                file = path, name = "geneExp/bin1/expression"
            ))
            bin1GeneDT <- data.table::setDT(rhdf5::h5read(
                file = path, name = "geneExp/bin1/gene"
            ))
            bin1DT[, gene_idx := rep(seq_len(nrow(bin1GeneDT)), bin1GeneDT$count)]
        }
        vmsg(.v = verbose, "Finished reading bin gef")
        list(
            type = "bin", exprDT = exprDT, geneDT = geneDT,
            bin1DT = bin1DT, bin1GeneDT = bin1GeneDT
        )
    } else {
        vmsg(.v = verbose, "Reading cellbin gef file...")
        exprDT <- geneDT <- cellDT <- NULL
        if (need_expr) {
            exprDT <- data.table::setDT(rhdf5::h5read(
                file = path, name = "cellBin/geneExp"
            ))
            geneDT <- data.table::setDT(rhdf5::h5read(
                file = path, name = "cellBin/gene"
            ))
            exprDT[, gene_idx := rep(seq_len(nrow(geneDT)), geneDT$cellCount)]
        }
        # cell table is small and needed for both spatlocs and expression
        # matrix column ordering, so read it whenever either is requested
        if (need_expr || need_spat) {
            cellDT <- data.table::setDT(rhdf5::h5read(
                file = path, name = "cellBin/cell"
            ))
        }
        vmsg(.v = verbose, "Finished reading cellbin gef")
        list(type = "cell", exprDT = exprDT, geneDT = geneDT, cellDT = cellDT)
    }
}

# Build a giottoExprObj (wrapped in a list) from already-read gef data.
# Uses Matrix::sparseMatrix() directly from triplet data — avoids the
# memory-hungry dcast + Reduce(merge) approach entirely.
.stereoseq_build_expression <- function(gef_data, type, gene_column, spat_unit, verbose = NULL) {
    bin_ID <- gene_idx <- count <- x <- y <- cellID <- NULL  # data.table vars

    vmsg(.v = verbose, "Building expression matrix...")

    if (type == "bin") {
        exprDT <- gef_data$exprDT

        # assign integer bin IDs from unique (x, y) positions
        # use pre-computed bins from gef_data when available (set by gobject_fun)
        bins <- if (!is.null(gef_data$bins)) gef_data$bins else {
            b <- unique(exprDT[, c("x", "y")], by = c("x", "y"))
            b[, bin_ID := .I]
            b
        }
        dt <- merge(exprDT, bins, by = c("x", "y"))

        geneDT    <- gef_data$geneDT
        all_names <- as.character(geneDT[[gene_column]])   # O(n_genes) string conversion
        # derive gene_ids only from expressed genes (same behaviour as the old
        # sort(unique(exprDT$genes)) — zero-count genes are not included)
        expressed_names <- all_names[sort(unique(dt$gene_idx))]
        gene_ids    <- sort(unique(expressed_names))
        # map each geneDT index -> matrix row (two genes sharing a name share a row;
        # non-expressed genes map to NA but their indices never appear in dt$gene_idx)
        name_to_row <- match(all_names, gene_ids)
        n_bins   <- nrow(bins)

        expMatrix <- Matrix::sparseMatrix(
            i        = name_to_row[dt$gene_idx],
            j        = dt$bin_ID,
            x        = as.integer(dt$count),
            dims     = c(length(gene_ids), n_bins),
            dimnames = list(gene_ids, paste0("bin_", seq_len(n_bins)))
        )
    } else {
        exprDT <- gef_data$exprDT
        cellDT <- gef_data$cellDT

        geneDT    <- gef_data$geneDT
        all_names <- as.character(geneDT[[gene_column]])   # O(n_genes) string conversion
        # derive gene_ids only from expressed genes (same behaviour as the old
        # sort(unique(exprDT$genes)) — zero-count genes are not included)
        expressed_names <- all_names[sort(unique(exprDT$gene_idx))]
        gene_ids    <- sort(unique(expressed_names))
        # map each geneDT index -> matrix row (non-expressed genes map to NA but
        # their indices never appear in exprDT$gene_idx)
        name_to_row <- match(all_names, gene_ids)

        cell_ids <- paste0("cell_", cellDT$id)
        # map raw cellID to 1-based column index
        cell_idx_map <- data.table::setattr(
            seq_len(nrow(cellDT)), "names", as.character(cellDT$id)
        )

        expMatrix <- Matrix::sparseMatrix(
            i        = name_to_row[exprDT$gene_idx],
            j        = cell_idx_map[as.character(exprDT$cellID)],
            x        = as.integer(exprDT$count),
            dims     = c(length(gene_ids), length(cell_ids)),
            dimnames = list(gene_ids, cell_ids)
        )
    }

    vmsg(.v = verbose, "Finished expression matrix")

    expr_obj <- createExprObj(
        expression_data = expMatrix,
        name            = "raw",
        spat_unit       = spat_unit,
        feat_type       = "rna",
        provenance      = spat_unit
    )
    list(expr_obj)
}

# Build a giottoBinPoints from already-read bin1 gef data.
# bin1 (0.5 µm DNB resolution) is always used as the source — this is the
# highest-resolution data the platform produces and the correct input for
# polygon-based aggregation with calculateOverlap().
.stereoseq_build_binpoints <- function(gef_data, gene_column, negative_y,
                                       spat_unit, verbose = NULL) {
    bin_ID <- NULL  # data.table var
    vmsg(.v = verbose, "Building giottoBinPoints from bin1...")

    bin1DT    <- gef_data$bin1DT
    bin1GeneDT <- gef_data$bin1GeneDT

    # unique (x, y) positions → bin IDs
    bins <- unique(bin1DT[, c("x", "y")], by = c("x", "y"))
    bins[, bin_ID := .I]
    dt <- merge(bin1DT, bins, by = c("x", "y"))

    all_names   <- as.character(bin1GeneDT[[gene_column]])
    expressed   <- all_names[sort(unique(dt$gene_idx))]
    gene_ids    <- sort(unique(expressed))
    name_to_row <- match(all_names, gene_ids)
    n_bins      <- nrow(bins)

    expMatrix <- Matrix::sparseMatrix(
        i        = name_to_row[dt$gene_idx],
        j        = dt$bin_ID,
        x        = as.integer(dt$count),
        dims     = c(length(gene_ids), n_bins),
        dimnames = list(gene_ids, paste0("bin_", seq_len(n_bins)))
    )

    # build spatlocs from bin1 positions
    spat_locs <- data.table::copy(bins)
    spat_locs[, cell_ID := paste0("bin_", bin_ID)]
    spat_locs <- spat_locs[, .(cell_ID, x, y)]
    spat_locs[, x := as.integer(x)]
    spat_locs[, y := as.integer(y)]
    if (isTRUE(negative_y)) spat_locs[, y := 0L - y]

    sl <- createSpatLocsObj(
        coordinates = spat_locs,
        name        = "raw",
        spat_unit   = spat_unit,
        provenance  = spat_unit,
        verbose     = FALSE
    )
    expr_obj <- createExprObj(
        expression_data = expMatrix,
        name            = "raw",
        spat_unit       = spat_unit,
        feat_type       = "rna",
        provenance      = spat_unit
    )

    # a DNB covers [x, x + 1) along both axes of the GEF; with negative_y,
    # the unit below its point. The cellbin GEF counts every DNB a cell
    # covers, so cells take DNBs by area (GiottoClass::extract_bin_overlap())
    gbp <- createGiottoBinPoints(
        expr_values  = expr_obj,
        spatial_locs = sl,
        feat_type    = "rna",
        bin_width    = 1,
        bin_offset   = c(0.5, if (isTRUE(negative_y)) -0.5 else 0.5),
        bin_overlap  = "area"
    )
    spatUnit(gbp) <- spat_unit

    vmsg(.v = verbose, sprintf(
        "Finished giottoBinPoints: %d genes x %d bin1 positions",
        length(gene_ids), n_bins
    ))
    gbp
}

# The bin size of "bin<N>" as a number
.stereoseq_bin_n <- function(bin_size) as.numeric(sub("^bin", "", bin_size))

# Build a spatLocsObj from already-read gef data. A bin is placed at its
# center: its gef coordinates, the bin's lowest x and y, plus half the bin size.
.stereoseq_build_spatlocs <- function(gef_data, type, negative_y, spat_unit,
                                      bin_size = spat_unit, verbose = NULL) {
    x <- y <- bin_ID <- cell_ID <- NULL  # data.table vars

    vmsg(.v = verbose, "Building spatial locations...")

    if (type == "bin") {
        exprDT    <- gef_data$exprDT
        # use pre-computed bins from gef_data when available (set by gobject_fun);
        # copy() is required because `:=` below mutates in place (data.table semantics)
        spat_locs <- if (!is.null(gef_data$bins)) {
            data.table::copy(gef_data$bins)
        } else {
            b <- unique(exprDT[, c("x", "y")], by = c("x", "y"))
            b[, bin_ID := seq_len(nrow(b))]
            b
        }
        spat_locs[, cell_ID := paste0("bin_", bin_ID)]
        spat_locs <- spat_locs[, .(cell_ID, x, y)]
        half <- .stereoseq_bin_n(bin_size) / 2
        spat_locs[, x := as.numeric(x) + half]
        spat_locs[, y := as.numeric(y) + half]
        vmsg(.v = verbose, nrow(spat_locs), " bins in total")
    } else {
        cellDT <- gef_data$cellDT
        cellDT[, cell_ID := paste0("cell_", id)]
        spat_locs <- cellDT[, .(cell_ID, x, y)]
        spat_locs[, x := as.integer(x)]
        spat_locs[, y := as.integer(y)]
        vmsg(.v = verbose, nrow(spat_locs), " cells in total")
    }

    if (isTRUE(negative_y)) {
        spat_locs[, y := 0 - y]
    }

    sl <- createSpatLocsObj(
        coordinates = spat_locs,
        name        = "raw",
        spat_unit   = spat_unit,
        provenance  = spat_unit,
        verbose     = FALSE
    )
    vmsg(.v = verbose, "Finished spatial locations")
    sl
}

# The bins' grid position as cell metadata: array_row and array_col, the
# bin's lowest y and x over the bin size. `bins`: x, y and bin_ID per bin.
.stereoseq_bin_grid <- function(bins, bin_size) {
    n <- .stereoseq_bin_n(bin_size)
    data.table::data.table(
        cell_ID   = paste0("bin_", bins$bin_ID),
        array_row = as.integer(bins$y %/% n),
        array_col = as.integer(bins$x %/% n)
    )
}

# Public-facing expression loader: reads gef and returns list of giottoExprObj.
.stereoseq_expression <- function(path, type, bin_size, gene_column,
                                  spat_unit, verbose = NULL) {
    gef_data <- .stereoseq_read_gef(
        path     = path,
        type     = type,
        bin_size = bin_size,
        what     = "expression",
        verbose  = verbose
    )
    .stereoseq_build_expression(
        gef_data    = gef_data,
        type        = type,
        gene_column = gene_column,
        spat_unit   = spat_unit,
        verbose     = verbose
    )
}

# Public-facing spatlocs loader: reads gef and returns a spatLocsObj.
.stereoseq_spatlocs <- function(path, type, bin_size, gene_column,
                                negative_y, spat_unit, verbose = NULL) {
    gef_data <- .stereoseq_read_gef(
        path     = path,
        type     = type,
        bin_size = bin_size,
        what     = "spatlocs",
        verbose  = verbose
    )
    .stereoseq_build_spatlocs(
        gef_data   = gef_data,
        type       = type,
        negative_y = negative_y,
        spat_unit  = spat_unit,
        bin_size   = bin_size,
        verbose    = verbose
    )
}

# Public-facing binpoints loader: always reads bin1 (0.5 µm DNB resolution).
# The source gef must contain geneExp/bin1 (tissue.gef, full .gef, raw.gef).
.stereoseq_binpoints <- function(path, gene_column, negative_y,
                                 spat_unit, verbose = NULL) {
    gef_data <- .stereoseq_read_gef(
        path     = path,
        type     = "bin",  # bin1 lives in the bin gef, not cellbin
        bin_size = "bin1", # unused for binpoints read path, but required arg
        what     = "binpoints",
        verbose  = verbose
    )
    .stereoseq_build_binpoints(
        gef_data    = gef_data,
        gene_column = gene_column,
        negative_y  = negative_y,
        spat_unit   = spat_unit,
        verbose     = verbose
    )
}

# Build giottoPoints from already-read bin1 gef data: one point per spot and
# gene, at the spot's center (its gef x and y plus 0.5), with the spot's count
# of that gene as `count`.
.stereoseq_build_transcripts <- function(gef_data, gene_column, negative_y,
                                         verbose = NULL) {
    y <- NULL  # data.table var
    vmsg(.v = verbose, "Building transcript points from bin1...")

    bin1DT <- gef_data$bin1DT
    genes  <- as.character(gef_data$bin1GeneDT[[gene_column]])
    tx <- data.table::data.table(
        feat_ID = genes[bin1DT$gene_idx],
        x       = as.numeric(bin1DT$x) + 0.5,
        y       = as.numeric(bin1DT$y) + 0.5,
        count   = as.integer(bin1DT$count)
    )
    if (isTRUE(negative_y)) tx[, y := -y]

    gpoints <- createGiottoPoints(
        x               = tx,
        x_colname       = "x",
        y_colname       = "y",
        feat_ID_colname = "feat_ID",
        feat_type       = "rna",
        verbose         = FALSE
    )
    vmsg(.v = verbose, sprintf(
        "Finished transcript points: %d points of %d genes",
        nrow(tx), length(unique(tx$feat_ID))
    ))
    gpoints
}

# Public-facing transcripts loader: reads bin1 of a bin gef and returns
# giottoPoints.
.stereoseq_transcripts <- function(path, gene_column, negative_y,
                                   verbose = NULL) {
    gef_data <- .stereoseq_read_gef(
        path     = path,
        type     = "bin",
        bin_size = "bin1",
        what     = "binpoints",
        verbose  = verbose
    )
    .stereoseq_build_transcripts(
        gef_data    = gef_data,
        gene_column = gene_column,
        negative_y  = negative_y,
        verbose     = verbose
    )
}

# Load the H&E registered image from the image directory.
# Returns a giottoLargeImage or NULL if no image is found.
.stereoseq_image <- function(path, negative_y = TRUE, verbose = NULL) {
    vmsg(.v = verbose, "Attaching HE image...")

    he_image_path <- list.files(path = path, pattern = "_regist", full.names = TRUE)

    if (length(he_image_path) == 0L) {
        warning("[StereoSeq] No *_regist image found in image directory. Skipping.",
            call. = FALSE)
        return(NULL)
    }

    gimg <- createGiottoLargeImage(
        he_image_path[[1L]],
        name       = "image",
        negative_y = negative_y
    )
    vmsg(.v = verbose, "Finished attaching image")
    gimg
}


# Load the mask image and create cell polygons.
# `path` must be the full filepath to a *_HE_mask.tif file.
# Returns a giottoPolygon or NULL if path is NULL / file not found.
# Polygon y is the mask's row, counted from its first row; with
# negative_y = TRUE it is negated, as the spatial locations from the gef file.
.stereoseq_mask <- function(path, negative_y = TRUE, verbose = NULL) {
    if (is.null(path) || !file.exists(path)) {
        warning("[StereoSeq] No *_HE_mask.tif file found. Skipping mask polygons.",
            call. = FALSE)
        return(NULL)
    }
    vmsg(.v = verbose, "Creating polygons from mask...")
    # The path, not a raster opened here: createGiottoPolygonsFromMask() reads
    # it with terra::rast(noflip = TRUE), so a mask without a georeference (as
    # SAW writes) keeps its rows in file order. Opened here without noflip,
    # terra flips it.
    poly <- createGiottoPolygonsFromMask(
        maskfile        = path,
        calc_centroids  = TRUE
    )
    # The polygons come out with y = 0 at the image's bottom row. Down by the
    # full image height (not the polygons' extent: the tissue covers only part
    # of the image), row r is at y = -r, as the gef spatial locations with
    # negative_y; without it, mirrored about y = 0 to y = r.
    nrows <- nrow(terra::rast(path, noflip = TRUE))
    poly <- spatShift(poly, dy = -nrows)
    if (!isTRUE(negative_y)) poly <- flip(poly, direction = "vertical", y0 = 0)
    vmsg(.v = verbose, "Finished creating polygons from mask")
    poly
}


# Build a giottoPolygon from the cellBorder dataset in a cellbin GEF.
# cellBorder is a 2 x 32 x ncells int16 array of (x, y) offsets from each
# cell centroid. Unused polygon points are encoded as 32767 (int16 max).
# This is ~200x faster than createGiottoPolygonsFromMask() and lives in the
# same coordinate space as the gef cell centroids — no image reading needed.
.stereoseq_build_polygons_from_border <- function(path, negative_y = TRUE,
                                                   verbose = NULL) {
    cell_idx <- bx <- by <- x <- y <- NULL  # data.table vars

    vmsg(.v = verbose, "Reading cellBorder from cellbin gef...")
    border <- rhdf5::h5read(path, "cellBin/cellBorder")  # 2 x 32 x ncells
    cell   <- data.table::setDT(rhdf5::h5read(path, "cellBin/cell"))
    ncells <- nrow(cell)

    # flatten 2 x 32 x ncells array: column-major, so point index varies fastest
    dt <- data.table::data.table(
        cell_idx = rep(seq_len(ncells), each = 32L),
        bx = as.vector(border[1L,,]),
        by = as.vector(border[2L,,])
    )
    dt <- dt[bx != 32767L & by != 32767L]
    dt[, x := cell$x[cell_idx] + bx]
    dt[, y := cell$y[cell_idx] + by]

    if (isTRUE(negative_y)) {
        # Negate y to match the spatloc convention (0 - y_gef), identical to
        # how .stereoseq_build_spatlocs() transforms GEF cell coordinates.
        # y_gef increases downward from 0 at top; negation places origin at
        # top-left with y in (-max_y, 0].
        dt[, y := 0L - y]
    }

    # close each polygon by appending its first point
    close_dt <- dt[, .SD[1L], by = cell_idx]
    dt <- rbind(dt, close_dt)
    data.table::setorder(dt, cell_idx)

    geom_mat <- as.matrix(
        dt[, .(geom = cell_idx, part = 1L, x, y, hole = 0L)]
    )
    sv <- terra::vect(geom_mat, type = "polygons")

    # assign cell IDs matching the gef cell table
    sv$poly_ID <- paste0("cell_", cell$id)

    vmsg(.v = verbose, sprintf(
        "Finished cellBorder polygons: %d cells", ncells
    ))

    # the constructor fills the ID cache and repairs self-intersecting
    # outlines (option `giotto.make_valid`)
    createGiottoPolygon(sv, name = "cell", calc_centroids = TRUE,
        verbose = FALSE)
}

# Public-facing polygon loader from cellBorder.
.stereoseq_polygons <- function(path, negative_y = TRUE, verbose = NULL) {
    package_check(pkg_name = "rhdf5", repository = "Bioc")
    .stereoseq_build_polygons_from_border(
        path       = path,
        negative_y = negative_y,
        verbose    = verbose
    )
}


# -------------------------------------------------------------------------
# createGiottoStereoSeqObjectBin
# -------------------------------------------------------------------------

#' @title Create Stereo-seq Giotto Object from Square Bin Data
#' @name createGiottoStereoSeqObjectBin
#' @description Convenience function to create a Giotto object from a
#' Stereo-seq `outs` directory using square bin (squarebin) expression data.
#' Point `stereoseq_dir` directly at the `outs` directory produced by the SAW
#' pipeline. For lower-level loading of individual pieces of data, see
#' [importStereoSeq()].
#'
#' @param stereoseq_dir filepath to the Stereo-seq `outs` directory, with
#'   `feature_expression/` and `image/` subdirectories, or to a folder holding
#'   the GEF and registered image files directly (as downloaded from STOmics).
#' @param bin_size character. Bin size level to load. One of `"bin1"`,
#'   `"bin5"`, `"bin10"`, `"bin20"`, `"bin50"`, `"bin100"` (default),
#'   `"bin150"`, `"bin200"`. List available bins with
#'   `rhdf5::h5ls("path/to/*.tissue.gef")`.
#' @param gene_column character. Feature identifier column. One of
#'   `"geneName"` (default) or `"geneID"`.
#' @param negative_y logical. Map data to negative y spatial values
#'   (default `TRUE`). Origin is placed at the upper-left.
#' @param gef_type character. Which .gef to use, "tissue" (default), "full", 
#' or "raw". The default `"tissue"` includes only bins that overlap the 
#' detected tissue. If you need the full capture array, use `"full"`.
#' @param load_expression logical. Whether to load the expression matrix.
#'   Uses `Matrix::sparseMatrix()` directly from the gef triplet data for
#'   memory efficiency. Set to `FALSE` to skip.
#' @param load_spatlocs logical. Whether to load spatial locations.
#' @param load_binpoints logical (default `FALSE`). Whether to load a
#'   [giottoBinPoints-class] object — the most memory-efficient representation.
#'   Data stays as integer triplets + `SpatVector`; no matrix is created.
#'   Useful for very large/fine bin datasets or as input to
#'   [calculateOverlap()] with custom polygons.
#' @param load_transcripts logical (default `FALSE`). Whether to load the
#'   bin1 spots of the bin GEF as [giottoPoints-class]: one point per spot and
#'   gene, at the spot's center, with the spot's count of that gene as
#'   `count`. Cannot be combined with `load_binpoints`.
#' @param load_image logical. Whether to load the H&E registered image.
#' @param load_mask logical (default `TRUE`). Whether to create cell polygons
#'   from the `*_HE_mask.tif` file in `stereoseq_dir/image/`. Uses
#'   [createGiottoPolygonsFromMask()] with `calc_centroids = TRUE`.
#' @param gef_path (optional) direct filepath to the `*.tissue.gef` file.
#'   Auto-detected from `stereoseq_dir` when not provided.
#' @param image_path (optional) filepath or directory for the image.
#'   Auto-detected from `stereoseq_dir/image/` when not provided.
#' @param mask_path (optional) direct filepath to the `*_HE_mask.tif` file.
#'   Auto-detected from `stereoseq_dir/image/` when not provided.
#' @param backend (optional) a `gsource`-inheriting project backend (typically
#' produced by `GiottoDisk::sourceCreate()`). When provided, creates the
#' `giotto` object as a managed on-disk project.
#' @param instructions giotto instructions to apply.
#' @param verbose verbosity
#'
#' @returns giotto object
#' @examples
#' if (FALSE) {
#' g <- createGiottoStereoSeqObjectBin(
#'     stereoseq_dir = "path/to/outs",
#'     bin_size = "bin100"
#' )
#' }
#' @seealso [importStereoSeq()] [createGiottoStereoSeqObjectCell()]
#' @export
createGiottoStereoSeqObjectBin <- function(
    stereoseq_dir,
    bin_size        = "bin100",
    gene_column     = c("geneName", "geneID"),
    negative_y      = TRUE,
    gef_type        = c("tissue", "full", "raw"),
    load_expression = TRUE,
    load_spatlocs   = TRUE,
    load_binpoints  = FALSE,
    load_transcripts = FALSE,
    load_image      = TRUE,
    load_mask       = TRUE,
    gef_path        = NULL,
    image_path      = NULL,
    mask_path       = NULL,
    backend         = NULL,
    instructions    = NULL,
    verbose         = NULL) {

    reader <- importStereoSeq(
        stereoseq_dir = stereoseq_dir,
        type          = "bin",
        bin_size      = bin_size,
        gene_column   = match.arg(gene_column, c("geneName", "geneID")),
        negative_y    = negative_y,
        gef_type      = match.arg(gef_type, c("tissue", "full", "raw")),
        backend       = backend
    )

    read_args <- list(
        load_expression = load_expression,
        load_spatlocs   = load_spatlocs,
        load_binpoints  = load_binpoints,
        load_image      = load_image,
        load_mask       = load_mask,
        load_polygons   = FALSE,   # bin type has no cellBorder
        instructions    = instructions,
        verbose         = verbose
    )

    if (isTRUE(load_transcripts)) read_args$load_transcripts <- TRUE
    if (!is.null(gef_path))   read_args$gef_path   <- gef_path
    if (!is.null(image_path)) read_args$image_path <- image_path
    if (!is.null(mask_path))  read_args$mask_path  <- mask_path

    do.call(reader$create_gobject, read_args)
}


# -------------------------------------------------------------------------
# createGiottoStereoSeqObjectCell
# -------------------------------------------------------------------------

#' @title Create Stereo-seq Giotto Object from Cell Bin Data
#' @name createGiottoStereoSeqObjectCell
#' @description Convenience function to create a Giotto object from a
#' Stereo-seq `outs` directory using cell bin (cellbin) expression data.
#' Point `stereoseq_dir` directly at the `outs` directory produced by the SAW
#' pipeline. For lower-level loading of individual pieces of data, see
#' [importStereoSeq()].
#'
#' @param stereoseq_dir filepath to the Stereo-seq `outs` directory, with
#'   `feature_expression/` and `image/` subdirectories, or to a folder holding
#'   the GEF and registered image files directly (as downloaded from STOmics).
#' @param gene_column character. Feature identifier column. One of
#'   `"geneName"` (default) or `"geneID"`.
#' @param negative_y logical. Map data to negative y spatial values
#'   (default `TRUE`). Origin is placed at the upper-left.
#' @param gef_type character. Which .gef to use, "adjusted_cellbin" (default) 
#' or "cellbin". 
#' @param load_expression logical. Whether to load the expression matrix.
#'   Uses `Matrix::sparseMatrix()` directly from the gef triplet data for
#'   memory efficiency. Set to `FALSE` to skip.
#' @param load_spatlocs logical. Whether to load spatial locations.
#' @param load_binpoints logical (default `FALSE`). Whether to also load a
#'   [giottoBinPoints-class] object — the most memory-efficient representation.
#'   Data stays as integer triplets + `SpatVector`; no matrix is created.
#' @param load_transcripts logical (default `FALSE`). Whether to load the
#'   bin1 spots of the bin GEF as [giottoPoints-class]: one point per spot and
#'   gene, at the spot's center, with the spot's count of that gene as
#'   `count`. Cannot be combined with `load_binpoints`.
#' @param load_image logical. Whether to load the H&E registered image.
#' @param load_polygons logical. Whether to load the cell boundaries polygons.
#' @param load_mask logical (default `TRUE`). Whether to create cell polygons
#'   from the `*_HE_mask.tif` file in `stereoseq_dir/image/`. Uses
#'   [createGiottoPolygonsFromMask()] with `calc_centroids = TRUE`.
#' @param gef_path (optional) direct filepath to the `*.adjusted.cellbin.gef`
#'   file. Auto-detected from `stereoseq_dir` when not provided.
#' @param image_path (optional) filepath or directory for the image.
#'   Auto-detected from `stereoseq_dir/image/` when not provided.
#' @param mask_path (optional) direct filepath to the `*_HE_mask.tif` file.
#'   Auto-detected from `stereoseq_dir/image/` when not provided.
#' @param backend (optional) a `gsource`-inheriting project backend (typically
#' produced by `GiottoDisk::sourceCreate()`). When provided, creates the
#' `giotto` object as a managed on-disk project.
#' @param instructions giotto instructions to apply.
#' @param verbose verbosity
#'
#' @returns giotto object
#' @examples
#' if (FALSE) {
#' g <- createGiottoStereoSeqObjectCell(
#'     stereoseq_dir = "path/to/outs"
#' )
#' }
#' @seealso [importStereoSeq()] [createGiottoStereoSeqObjectBin()]
#' @export
createGiottoStereoSeqObjectCell <- function(
    stereoseq_dir,
    gene_column     = c("geneName", "geneID"),
    negative_y      = TRUE,
    gef_type        = c("adjusted_cellbin", "cellbin"),
    load_expression = TRUE,
    load_spatlocs   = TRUE,
    load_binpoints  = FALSE,
    load_transcripts = FALSE,
    load_image      = TRUE,
    load_polygons   = TRUE,
    load_mask       = FALSE,
    gef_path        = NULL,
    image_path      = NULL,
    mask_path       = NULL,
    backend         = NULL,
    instructions    = NULL,
    verbose         = NULL) {

    reader <- importStereoSeq(
        stereoseq_dir = stereoseq_dir,
        type          = "cell",
        gene_column   = match.arg(gene_column, c("geneName", "geneID")),
        negative_y    = negative_y,
        gef_type      = match.arg(
            gef_type, c("adjusted_cellbin", "cellbin")
        ),
        backend       = backend
    )

    read_args <- list(
        load_expression = load_expression,
        load_spatlocs   = load_spatlocs,
        load_binpoints  = load_binpoints,
        load_image      = load_image,
        load_polygons   = load_polygons,
        load_mask       = load_mask,
        instructions    = instructions,
        verbose         = verbose
    )

    if (isTRUE(load_transcripts)) read_args$load_transcripts <- TRUE
    if (!is.null(gef_path))   read_args$gef_path   <- gef_path
    if (!is.null(image_path)) read_args$image_path <- image_path
    if (!is.null(mask_path))  read_args$mask_path  <- mask_path

    do.call(reader$create_gobject, read_args)
}



# -------------------------------------------------------------------------
# createGiottoStereoSeqObject (deprecated)
# -------------------------------------------------------------------------

#' Create Stereo-seq Giotto Object
#'
#' @param stereoseq_dir filepath to the exported Stereo-seq directory.
#' @param type character. Use "squarebin" to read expression at different bin
#' levels (default), "cellbin" to read expression at cell resolution, or
#' "subcellular" to read individual transcripts and cell boundaries.
#' @param bin_size bin size. Choose a value from "bin1", "bin5", "bin10",
#' "bin20", "bin50", "bin100", "bin150", or "bin200". List the available bins
#' in your sample using rhdf5::h5ls("path/to/*.tissue.gef").
#' Only needed when using type = "squarebin".
#' @param gene_column (optional) character. Which column contains the gene names
#' within the geneExp information. Choose from "geneName" (default), or "geneID"
#' @param verbose logical. Be verbose.
#' @param h5_file (optional) name to create an on-disk HDF5 file.
#' @param instructions list of instructions or output result
#' @param negative_y logical. Map data to negative y spatial values during
#' automatic alignment (Default = TRUE). Meaning that origin is in upper left
#' instead of lower left.
#' from \code{\link{createGiottoInstructions}}
#' @returns Giotto Stereo-seq object
#' @details This function is deprecated. Use [createGiottoStereoSeqObjectBin()]
#' for square bin data or [createGiottoStereoSeqObjectCell()] for cell bin data.
#' The `"subcellular"` type is still only available through this function.
#' @seealso [importStereoSeq()] [createGiottoStereoSeqObjectBin()]
#' [createGiottoStereoSeqObjectCell()]
#' @export
createGiottoStereoSeqObject <- function(
        stereoseq_dir,
        type = "squarebin",
        bin_size = "bin100",
        gene_column = "geneName",
        negative_y = TRUE,
        shift_polygon_y = 0,
        verbose = TRUE,
        h5_file = NULL,
        instructions = NULL) {

    if (type != "subcellular") {
        .Deprecated(
            msg = paste0(
                "'createGiottoStereoSeqObject' is deprecated.\n",
                "Use 'createGiottoStereoSeqObjectBin()' for square bin outputs or\n",
                "'createGiottoStereoSeqObjectCell()' for cell bin outputs."
            )
        )
    }

    # data.table vars
    genes <- gene_idx <- x <- y <- sdimx <- sdimy <- cell_ID <- bin_ID <-
        count <- i.bin_ID <- NULL

    # package check
    package_check(pkg_name = "rhdf5", repository = "Bioc")

    # directory check
    if (!file.exists(stereoseq_dir)) stop(
        "Path to Stereo-seq directory does not exist")

    dir_files <- list.files(
        file.path(stereoseq_dir, "outs", "feature_expression"))

    # file reading type check
    if(!type %in% c("squarebin", "cellbin", "subcellular")) stop(
        "'type' should be either 'squarebin', 'cellbin', or 'subcellular'")

    # Read squarebin
    if(type == "squarebin") {
        expression_file <- file.path(
            stereoseq_dir, "outs", "feature_expression",
            dir_files[grep(".tissue.gef", dir_files)])

        if (!file.exists(expression_file)) stop(
            "Path to expression file ",
            file.path(
                stereoseq_dir, "outs", "feature_expression", ".tissue.gef"),
            " does not exist")

        # check if proper bin_size is selected. These are determined in SAW pipeline
        vmsg(.v = verbose, "Reading expression file... \n")

        bin_size_options <- c("bin1", "bin5", "bin10",
                              "bin20", "bin50", "bin100",
                              "bin150", "bin200")
        if (!(bin_size %in% bin_size_options)) {
            stop("Please select valid bin size, see
            ?createGiottoStereoSeqObject for details.")
        }

        # check valid gene_column value
        if(!gene_column %in% c("geneName", "geneID")) stop(
            "Provide a valid 'gene_column' value. It should be 'geneName' or
            'geneID'")

        # 1. read tissue.gef file at specific bin size
        geneExpData <- rhdf5::h5read(
            file = expression_file,
            name = paste0("geneExp/", bin_size)
        )

        exprDT <- data.table::setDT(geneExpData[["expression"]])
        geneDT <- data.table::setDT(geneExpData[["gene"]])
        exprDT[, `:=`(genes, rep(x = geneDT[[gene_column]], geneDT$count))]

        vmsg(.v = verbose, "Finished reading in tissue.gef")
    }

    # Read cellbin
    if(type == "cellbin") {
        expression_file <- file.path(
            stereoseq_dir, "outs", "feature_expression",
            dir_files[grep(".adjusted.cellbin.gef", dir_files)])

        if (!file.exists(expression_file)) stop(
            "Path to expression file ",
            file.path(
                stereoseq_dir, "outs", "feature_expression", ".adjusted.cellbin.gef"),
            " does not exist")

        # 1. read .adjusted.cellbin.gef file
        vmsg(.v = verbose, "Reading expression file... \n")

        geneExpData <- rhdf5::h5read(
            file = expression_file,
            name = "cellBin"
        )

        exprDT <- data.table::setDT(geneExpData[["geneExp"]])
        geneDT <- data.table::setDT(geneExpData[["gene"]])

        # check valid gene_column value
        if(!gene_column %in% c("geneName", "geneID")) stop(
            "Provide a valid 'gene_column' value. It should be 'geneName' or
            'geneID'")

        exprDT[, `:=`(genes, rep(x = geneDT[[gene_column]], geneDT$cellCount))]

        vmsg(.v = verbose, "Finished reading in adjusted.cellbin.gef")
    }

    # Read subcellular
    if(type == "subcellular") {

        vmsg(.v = verbose, "Reading transcripts file ...\n")

        expression_file <- file.path(
            stereoseq_dir, "outs", "feature_expression",
            dir_files[grep(".adjusted.cellbin.gef", dir_files)])

        if (!file.exists(expression_file)) stop(
            "Path to file ",
            file.path(
                stereoseq_dir, "outs", "feature_expression",
                ".adjusted.cellbin.gef"),
            " does not exist")

        geneExpData <- rhdf5::h5read(
            file = expression_file,
            name = "cellBin"
        )
        geneDT <- data.table::setDT(geneExpData[["gene"]])

        if (!file.exists(expression_file)) stop(
            "Path to transcripts file ",
            file.path(
                stereoseq_dir, "outs", "feature_expression",
                "_raw_barcode_gene_exp.txt"),
            " does not exist")

        transcripts_file <- file.path(
            stereoseq_dir, "outs", "feature_expression",
            dir_files[grep("_raw_barcode_gene_exp.txt", dir_files)])

        # read transcripts file with gene locations
        transcripts <- data.table::fread(transcripts_file)

        vmsg(.v = verbose, "Reading cell boundaries...\n")

        files_list <- list.files(file.path(stereoseq_dir, "outs", "image"))
        mask_file <- files_list[grep("_HE_mask.tif$", files_list)]

        # Check that mask file exists
        if(is.null(mask_file)) {
            stop("The expected mask file was not found in the image directory.
                 Make sure a *_HE_mask.tif files is located under outs/image/")
        }

        # Read polygons from mask
        mask_poly <- createGiottoPolygonsFromMask(
            maskfile = file.path(stereoseq_dir, "outs", "image", mask_file),
            calc_centroids = TRUE
        )

    }

    # 2. create spatial locations
    vmsg(.v = verbose, "Creating spatial_locations... \n")

    if(type == "squarebin") {
        spatial_locations <- unique(exprDT[, c("x", "y")], by = c("x", "y"))
        spatial_locations[, bin_ID := seq_len(nrow(spatial_locations))]

        vmsg(.v = verbose, nrow(spatial_locations), " bins in total \n")
    }

    if(type == "cellbin") {
        cellDT <- data.table::setDT(geneExpData[["cell"]])
        cellDT[, cell_ID := paste0("cell_", id)]
        spatial_locations <- cellDT[, .(cell_ID, x, y)]

        vmsg(.v = verbose, nrow(spatial_locations), " cells in total \n")
    }

    if(type == "subcellular") {

        if(isTRUE(negative_y)) {
            mask_poly <- terra::flip(mask_poly)
        }

        spatial_locations <- as.data.frame(
            terra::geom(terra::centroids(mask_poly)))
        spatial_locations$cell_ID <- paste0("cell_", spatial_locations$geom)
        spatial_locations <- spatial_locations[, c("x", "y", "cell_ID")]

        spat_locs <- createSpatLocsObj(coordinates = spatial_locations,
                                       spat_unit = "cell",
                                       name = "raw")

        vmsg(.v = verbose, nrow(spatial_locations),
            " polygons (cells) in total \n")

        # merge with geneID column
        transcript_locs <- merge(transcripts, geneDT[, .(geneID, geneName)])
        transcript_locs <- as.data.frame(transcript_locs)[
            , c("x", "y", gene_column, "readCount")]
        colnames(transcript_locs)[3] <- "feat_ID"
        colnames(transcript_locs)[4] <- "count"

        if(isTRUE(negative_y)) {
            transcript_locs$y <- 0 - transcript_locs$y
        } else {
            max_y <- max(transcript_locs$y)
            middle_point <- max_y/2
            transcript_locs$y <- 2*middle_point - transcript_locs$y
        }

        # Create giotto points
        g_points <- createGiottoPoints(x = transcript_locs)
        g_points <- crop(g_points, terra::ext(mask_poly))

        vmsg(.v = verbose, nrow(transcript_locs), " transcripts in total \n")
    }

    vmsg(.v = verbose, "Finished spatial_locations \n")

    # Create expression matrix
    if(type %in% c("squarebin", "cellbin")) {
        vmsg(.v = verbose, "Creating expression matrix... \n")

        if(type == "squarebin") {
            exprDT <- merge(exprDT, spatial_locations, by = c("x", "y"))
            exprDT <- exprDT[, .(bin_ID, genes, count)]
            exprDT[, count := as.integer(count)]
            exprDT[, bin_ID := as.integer(bin_ID)]

            genes_in_exprDT <- sort(unique(exprDT$genes))
            genes_in_exprDT_chunks <- split(genes_in_exprDT, ceiling(seq_along(genes_in_exprDT)/1000))

            w_list <- list()
            w_list <- lapply(genes_in_exprDT_chunks, function(x)
                exprDT[genes %in% x])
            w_list <- lapply(w_list , function(z)
                data.table::dcast(
                    z,
                    bin_ID ~ genes,
                    value.var = 'count',
                    fun.aggregate = sum))

            expMatrix <- Reduce(function( ... ) merge(
                ... ,
                by = "bin_ID",
                all = TRUE),
                w_list)

            rownames_matrix <- paste0("bin_", expMatrix$bin_ID)
            expMatrix <- as.matrix(expMatrix[, -1, with = FALSE])
            rownames(expMatrix) <- rownames_matrix
            expMatrix[is.na(expMatrix)] <- 0
            expMatrix <- Matrix::Matrix(expMatrix, sparse = TRUE)
            expMatrix <- t(expMatrix)

            spatial_locations[, cell_ID := paste0("bin_", bin_ID)]
            spatial_locations <- spatial_locations[, c("x", "y", "cell_ID")]
        }

        if(type == "cellbin") {
            exprDT <- exprDT[, .(cellID, genes, count)]
            exprDT[, cellID := as.integer(cellID)]
            exprDT[, count := as.integer(count)]

            genes_in_exprDT <- sort(unique(exprDT$genes))
            genes_in_exprDT_chunks <- split(genes_in_exprDT, ceiling(seq_along(genes_in_exprDT)/1000))

            w_list <- list()
            w_list <- lapply(genes_in_exprDT_chunks, function(x)
                exprDT[genes %in% x])
            w_list <- lapply(w_list , function(z)
                data.table::dcast(
                    z,
                    cellID ~ genes,
                    value.var = 'count',
                    fun.aggregate = sum))

            expMatrix <- Reduce(function( ... ) merge(
                ... ,
                by = "cellID",
                all = TRUE),
                w_list)

            rownames_matrix <- paste0("cell_", expMatrix$cellID)
            expMatrix <- as.matrix(expMatrix[, -1, with = FALSE])
            rownames(expMatrix) <- rownames_matrix
            expMatrix[is.na(expMatrix)] <- 0
            expMatrix <- Matrix::Matrix(expMatrix, sparse = TRUE)
            expMatrix <- t(expMatrix)
        }

        vmsg(.v = verbose, "finished expression matrix")
    }

    # Create Giotto object
    vmsg(.v = verbose, "Creating giotto object... \n")

    if(type %in% c("squarebin", "cellbin")) {
        # ensure first non-numerical col is cell_ID
        spatial_locations[, x := as.integer(x)]
        spatial_locations[, y := as.integer(y)]


        if(isTRUE(negative_y)) {
            spatial_locations[, y := 0 - y]
        }

        stereo <- createGiottoObject(
            expression = expMatrix,
            spatial_locs = spatial_locations,
            verbose = verbose,
            h5_file = h5_file,
            instructions = instructions
        )
    }

    if(type == "subcellular") {

        stereo <- giotto(instructions = instructions)

        # Add giotto points
        stereo <- setGiotto(stereo, g_points)

        # Add giotto polygons
        stereo <- setGiotto(stereo, mask_poly)

        # Add polygon centroids
        stereo <- setGiotto(stereo, spat_locs)

    }

    # 5. add image
    vmsg(.v = verbose, "Attaching HE image... \n")

    image_dir <- file.path(stereoseq_dir, "outs", "image")
    he_image_path <- list.files(
        path = image_dir, pattern = "_regist", full.names = TRUE)
    gimg <- createGiottoLargeImage(he_image_path,
                                   name = "image",
                                   negative_y = negative_y)

    stereo <- addGiottoLargeImage(
        gobject = stereo,
        largeImages = gimg,
        negative_y = negative_y,
        verbose = verbose
    )

    vmsg(.v = verbose, "Finished giotto object... \n")
    return(stereo)
}
