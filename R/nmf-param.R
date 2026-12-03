#' @include dimension_reduction.R
NULL

# ============================================================================
# NMF parameter classes: a VIRTUAL nmfParam (a reduceParam) with one concrete
# class per engine, dispatched through reduceData(x, param). x is features x
# cells; the result describes the columns (cells):
#   list(coords = cells x k, loadings = features x k, d, iter, tol)
#
# Engines:
#   rcppml  RcppML::nmf(), in memory (the long-standing engine)
#   als     alternating least squares with non-negative least squares by
#           coordinate descent, written as passes over the cells so that the
#           same arithmetic runs on a matrix and, in GiottoDisk, streams over
#           a disk store one cell window at a time
#   auto    rcppml in memory; each disk backend registers its own routing
#
# The ALS arithmetic lives in the exported nmf_als_*() / nmf_nnls() helpers,
# shared by the in-memory method here and the streaming method in GiottoDisk.
# ============================================================================

# ---- VIRTUAL + concrete ----------------------------------------------------

#' @title NMF parameter classes
#' @name nmfParam-class
#' @aliases rcppmlNmfParam-class alsNmfParam-class autoNmfParam-class
#' @description
#' Parameter classes for non-negative matrix factorization with
#' [reduceData()]: `rcppmlNmfParam` (RcppML), `alsNmfParam` (alternating
#' least squares, also streamed over disk-backed expression by GiottoDisk) and
#' `autoNmfParam` (chosen per data type). All extend the virtual `nmfParam`.
#' Build them with [nmfParam()].
#' @exportClass nmfParam
setClass("nmfParam", contains = c("VIRTUAL", "reduceParam"))

#' @rdname nmfParam-class
#' @exportClass rcppmlNmfParam
setClass("rcppmlNmfParam", contains = "nmfParam")

#' @rdname nmfParam-class
#' @exportClass alsNmfParam
setClass("alsNmfParam", contains = "nmfParam")

#' @rdname nmfParam-class
#' @exportClass autoNmfParam
setClass("autoNmfParam", contains = "nmfParam")


# ---- Factory ---------------------------------------------------------------

#' @title NMF parameters
#' @name nmfParam
#' @description
#' Settings for non-negative matrix factorization with [reduceData()]. The
#' input is features x cells; the result describes the cells. [runNMF()]
#' builds these internally.
#' @param method `"auto"` (default): RcppML for in-memory matrices. On
#'   GiottoDisk-backed expression, RcppML when the store fits the memory
#'   budget (`giottodisk.chunk_ram_frac`), otherwise the streaming ALS
#'   engine. `"rcppml"`: RcppML, in memory. `"als"`: alternating least
#'   squares, in memory or streamed over a disk store one cell window at a
#'   time.
#' @param k number of factors
#' @param scale logical. Scale the cell coordinates by each factor's weight
#'   (`d`); otherwise each factor's coordinates sum to 1.
#' @param tol,maxit stop when `1 - cor()` between the feature loadings of two
#'   iterations falls below `tol`, or after `maxit` iterations
#' @param seed integer seed for the random start; `NULL` for none
#' @param rev logical (`"rcppml"` only). Factorize the transpose; the result
#'   still describes the cells.
#' @param verbose logical. Show the engine's progress.
#' @param dry_run logical (`"auto"` only). `reduceData()` returns the engine
#'   it would run, as a concrete `nmfParam`, instead of running it.
#' @param ... further arguments for `RcppML::nmf()` (`"rcppml"` only)
#' @returns A concrete `nmfParam` subclass object. `reduceData()` returns a
#'   list with `coords` (cells x k), `loadings` (features x k), `d` (factor
#'   weights), `iter` and `tol`.
#' @references
#' DeBruine ZJ, Melcher K, Triche TJ (2021). Fast and robust non-negative
#' matrix factorization for single-cell experiments. bioRxiv.
#' \doi{10.1101/2021.09.01.458620}
#'
#' Lee DD, Seung HS (1999). Learning the parts of objects by non-negative
#' matrix factorization. *Nature* 401, 788-791. \doi{10.1038/44565}
#' @examples
#' m <- Matrix::rsparsematrix(50, 200, density = 0.2)
#' m@x <- abs(m@x)
#' dimnames(m) <- list(paste0("g", 1:50), paste0("c", 1:200))
#' res <- reduceData(m, nmfParam("als", k = 3))
#' dim(res$coords)
#' @md
#' @export
nmfParam <- function(method = c("auto", "rcppml", "als"), k = 20L,
    scale = TRUE, tol = 1e-4, maxit = 100L, seed = 1234L, rev = FALSE,
    verbose = FALSE, dry_run = FALSE, ...) {
    method <- match.arg(tolower(method), c("auto", "rcppml", "als"))
    checkmate::assert_count(k, positive = TRUE)
    checkmate::assert_number(tol, lower = 0)
    checkmate::assert_count(maxit, positive = TRUE)
    checkmate::assert_count(seed, null.ok = TRUE)
    cls <- switch(method,
        "auto" = "autoNmfParam",
        "rcppml" = "rcppmlNmfParam",
        "als" = "alsNmfParam")
    p <- new(cls, param = list(...))
    p$method <- method
    p$k <- as.integer(k)
    p$scale <- isTRUE(scale)
    p$tol <- tol
    p$maxit <- as.integer(maxit)
    p$seed <- if (is.null(seed)) NULL else as.integer(seed)
    p$rev <- isTRUE(rev)
    p$verbose <- isTRUE(verbose)
    if (identical(method, "auto")) p$dry_run <- isTRUE(dry_run)
    p
}

setMethod("methodCitation", signature("rcppmlNmfParam"), function(x, ...) {
    utils::bibentry("Article",
        author = c("Zachary J. DeBruine", "Karsten Melcher",
            "Timothy J. Triche Jr"),
        title = paste("Fast and robust non-negative matrix factorization for",
            "single-cell experiments"),
        journal = "bioRxiv", year = 2021,
        doi = "10.1101/2021.09.01.458620"
    )
})

setMethod("methodCitation", signature("alsNmfParam"), function(x, ...) {
    utils::bibentry("Article",
        author = c("Daniel D. Lee", "H. Sebastian Seung"),
        title = paste("Learning the parts of objects by non-negative matrix",
            "factorization"),
        journal = "Nature", year = 1999, volume = 401, pages = "788--791",
        doi = "10.1038/44565"
    )
})


# ---- auto routing ----------------------------------------------------------

# The concrete param for `method`, with the auto param's settings.
.nmf_resolve <- function(param, method) {
    knobs <- as.list(param@param)
    knobs$method <- NULL
    knobs$dry_run <- NULL
    do.call(nmfParam, c(list(method = method), knobs))
}

.nmf_run_resolved <- function(x, param, method, ...) {
    resolved <- .nmf_resolve(param, method)
    if (isTRUE(param$dry_run)) return(resolved)
    reduceData(x, resolved, ...)
}

#' @rdname reduceData
setMethod("reduceData",
    signature(x = "allMatrix", param = "autoNmfParam"),
    function(x, param, ...) {
        .nmf_run_resolved(x, param, "rcppml", ...)
    }
)

#' @rdname reduceData
setMethod("reduceData",
    signature(x = "ANY", param = "autoNmfParam"),
    function(x, param, ...) {
        # a disk store without a streaming method (an older GiottoDisk):
        # read it into memory, which GiottoDisk announces above its threshold
        if (inherits(x, "dataStore")) {
            x <- .read_expr_matrix(x)
        } else {
            warning("[reduceData(", class(x)[1L], ", autoNmfParam)] no ",
                "routing registered for '", class(x)[1L], "'; using ",
                "method = \"rcppml\".", call. = FALSE)
        }
        .nmf_run_resolved(x, param, "rcppml", ...)
    }
)


# ---- engines on in-memory matrices ------------------------------------------

#' @rdname reduceData
setMethod("reduceData",
    signature(x = "allMatrix", param = "rcppmlNmfParam"),
    function(x, param, ...) {
        p <- param@param
        extra <- p[setdiff(names(p), c("method", "k", "scale", "tol",
            "maxit", "seed", "rev", "verbose"))]
        do.call(.run_nmf_rcppml, c(list(x = t_flex(x), k = p$k,
            scale = p$scale, rev = p$rev, set_seed = !is.null(p$seed),
            seed_number = p$seed, verbose = p$verbose, tol = p$tol,
            maxit = p$maxit), extra))
    }
)

#' @rdname reduceData
setMethod("reduceData",
    signature(x = "allMatrix", param = "alsNmfParam"),
    function(x, param, ...) {
        p <- param@param
        k <- min(p$k, nrow(x), ncol(x))
        f <- nmf_als_init(nrow(x), k, p$seed)
        step <- list(change = Inf)
        iter <- 0L
        while (iter < p$maxit) {
            iter <- iter + 1L
            pass <- nmf_als_pass(f, x)
            step <- nmf_als_step(f, pass$CtC, pass$XC)
            f <- step$F
            if (step$change < p$tol) break
        }
        cc <- nmf_als_pass(f, x)$C
        nmf_als_result(f, t(cc), rownames(x), colnames(x), p$scale, iter,
            step$change)
    }
)


# ---- shared ALS arithmetic ---------------------------------------------------

#' @title Alternating least squares NMF building blocks
#' @name nmf_als
#' @description
#' The arithmetic of `nmfParam("als")`, shared by the in-memory method and
#' GiottoDisk's streaming method so both compute the same factorization.
#' For an expression `X` (features x cells), feature loadings `F` (features
#' x k) and cell coefficients `C` (k x cells):
#' * `nmf_als_init()`: a seeded random start for `F`;
#' * `nmf_als_pass()`: the coefficients of a block of cells given `F`, and
#'   that block's contribution to the next update (`CtC`, `XC`); summing
#'   these over blocks gives the whole data's;
#' * `nmf_als_step()`: the next `F` from the summed contributions, its
#'   columns scaled to sum to 1, and the change from the previous `F`;
#' * `nmf_als_result()`: the result list of `reduceData()`;
#' * `nmf_nnls()`: non-negative least squares, `min 1/2 c'Gc - b'c, c >= 0`
#'   for every column of `B`, by coordinate descent.
#' @param P,k number of features and of factors
#' @param seed integer seed, or `NULL`
#' @param F,F_old feature loadings, features x k
#' @param X expression block, features x cells (matrix or sparse matrix)
#' @param G,B Gram matrix (k x k) and right-hand sides (k x n)
#' @param CtC,XC summed `C C'` (k x k) and `X C'` (features x k)
#' @param Ct cell coefficients, cells x k
#' @param feat_ids,cell_ids feature and cell IDs
#' @param scale,iter,tol see [nmfParam()]
#' @param sweeps,eps maximum coordinate-descent sweeps, and the relative
#'   change that stops them
#' @param block number of columns solved at a time; small blocks keep the
#'   temporaries small
#' @returns see Description
#' @keywords internal
#' @export
nmf_als_init <- function(P, k, seed = NULL) {
    draw <- function() matrix(stats::runif(P * k), P, k)
    if (is.null(seed)) draw() else GiottoUtils::gwith_seed(seed, draw())
}

#' @rdname nmf_als
#' @export
nmf_als_pass <- function(F, X, G = crossprod(F)) {
    B <- as.matrix(Matrix::crossprod(F, X))
    cc <- nmf_nnls(G, B)
    list(C = cc, CtC = tcrossprod(cc),
        XC = as.matrix(X %*% t(cc)))
}

#' @rdname nmf_als
#' @export
nmf_als_step <- function(F_old, CtC, XC) {
    f <- t(nmf_nnls(CtC, t(XC)))
    s <- colSums(f)
    s[s == 0] <- 1
    f <- sweep(f, 2L, s, "/")
    change <- 1 - suppressWarnings(stats::cor(as.vector(f), as.vector(F_old)))
    if (is.na(change)) change <- Inf
    list(F = f, change = change)
}

#' @rdname nmf_als
#' @export
nmf_als_result <- function(F, Ct, feat_ids, cell_ids, scale, iter, tol) {
    d <- colSums(Ct)
    ord <- order(d, decreasing = TRUE)
    d <- d[ord]
    Ct <- Ct[, ord, drop = FALSE]
    F <- F[, ord, drop = FALSE]
    coords <- if (isTRUE(scale)) Ct else sweep(Ct, 2L, ifelse(d > 0, d, 1), "/")
    dims <- paste0("Dim.", seq_along(d))
    dimnames(coords) <- list(cell_ids, dims)
    dimnames(F) <- list(feat_ids, dims)
    list(coords = coords, loadings = F, d = unname(d), iter = iter,
        tol = tol)
}

#' @rdname nmf_als
#' @export
nmf_nnls <- function(G, B, sweeps = 50L, eps = 1e-8, block = 2048L) {
    B <- as.matrix(B)
    dn <- dimnames(B)
    dimnames(B) <- NULL
    n <- ncol(B)
    x <- matrix(0, nrow(B), n)
    for (s in seq_len(ceiling(n / block)) * block - block + 1L) {
        j <- s:min(n, s + block - 1L)
        x[, j] <- .nmf_nnls_block(G, B[, j, drop = FALSE], sweeps, eps)
    }
    dimnames(x) <- dn
    x
}

.nmf_nnls_block <- function(G, B, sweeps, eps) {
    k <- nrow(G)
    x <- tryCatch(solve(G, B), error = function(e) {
        matrix(0, k, ncol(B))
    })
    x[x < 0] <- 0
    dg <- diag(G)
    dg[dg <= 0] <- .Machine$double.eps
    for (s in seq_len(sweeps)) {
        delta <- 0
        for (j in seq_len(k)) {
            new <- x[j, ] + (B[j, ] - drop(G[j, , drop = FALSE] %*% x)) / dg[[j]]
            new[new < 0] <- 0
            delta <- max(delta, abs(new - x[j, ]))
            x[j, ] <- new
        }
        if (delta <= eps * max(1, max(x))) break
    }
    x
}
