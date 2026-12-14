## Small helpers: operations on columns in the forms the fitting code uses.
##
## A column is a numeric vector in memory, or a remote column of 'XtX' (a
## lazy SQL expression over the rows of a remote design, from `with(D,
## ...)` or `D %*% b`). Arithmetic, comparisons, the Math functions, sum()
## and is.na() are generics that work on both. The functions below are those
## that have no generic: in memory the base functions, remotely the
## versions that `with()` puts in scope for remote columns.

## Is `x` remote data: a DBI connection, or the paths of Parquet files (a
## character vector is never the data of a model frame)? The rule of
## XtX::design_matrix().
xf_is_remote_data <- function(x) {
    inherits(x, "DBIConnection") || (is.character(x) && length(x) > 0L && is.null(dim(x)))
}

## a remote column of 'XtX'
xf_is_column <- function(x) inherits(x, "xtx_column")

## a plain double vector: the C kernels read it directly, without coercion
xf_plain <- function(x) is.double(x) && is.null(attributes(x))

## The functions of base R without a generic, for remote columns: those
## that with() puts in scope when it evaluates an expression over a remote
## design (they call the base function when no argument is a remote
## column). Taken once from the first remote design (xf_remote_init()).
xf_remote <- new.env(parent = emptyenv())

xf_remote_init <- function(D) {
    if (is.null(xf_remote$fns)) {
        xf_remote$fns <- with(D, list(ifelse = ifelse, pmax = pmax, pmin = pmin, pnorm = pnorm,
                                      qnorm = qnorm, dnorm = dnorm, pcauchy = pcauchy))
    }
    invisible(D)
}

xf_fn <- function(name, ...) {
    if (any(vapply(list(...), xf_is_column, NA))) {
        f <- xf_remote$fns[[name]]
        if (is.null(f)) stop("internal error: remote column functions not initialized", call. = FALSE)
        return(f(...))
    }
    get(name, envir = baseenv())(...)
}

## ifelse() of columns; `missing`: the value where `test` is NA (else NA).
xf_ifelse <- function(test, yes, no, missing = NULL) {
    if (xf_is_column(test) || xf_is_column(yes) || xf_is_column(no)) {
        out <- xf_fn("ifelse", test, yes, no)
        return(if (is.null(missing)) out else xf_fn("ifelse", is.na(test), missing, out))
    }
    n <- length(test)
    out <- if (length(no) == n) as.double(no) else rep_len(as.double(no), n)
    t <- which(test)
    out[t] <- if (length(yes) == 1L) yes else yes[t]
    na <- is.na(test)
    if (any(na)) out[na] <- if (is.null(missing)) NA_real_ else missing
    out
}

## pmax() and pmin() of two columns (no missing values where they are used)
xf_pmax <- function(a, b) xf_fn("pmax", a, b)
xf_pmin <- function(a, b) xf_fn("pmin", a, b)

## distribution functions on columns
xf_pnorm <- function(x) if (xf_is_column(x)) xf_fn("pnorm", x) else stats::pnorm(x)
xf_qnorm <- function(x) if (xf_is_column(x)) xf_fn("qnorm", x) else stats::qnorm(x)
xf_dnorm <- function(x) if (xf_is_column(x)) xf_fn("dnorm", x) else stats::dnorm(x)
xf_pcauchy <- function(x) if (xf_is_column(x)) xf_fn("pcauchy", x) else stats::pcauchy(x)

## A remote column stored in a temporary table (with() of 'XtX', `compute =
## TRUE`), so that the expressions built on it read its values instead of
## repeating its SQL: the steps of a GLM nest the linear predictor in the
## fitted means, the variance and the working columns, whose SQL would
## otherwise grow with each use. Anything else is returned as it is.
xf_store <- function(D, v) {
    if (!xf_is_column(v) || !inherits(D, "xtx_remote")) return(v)
    eval(call("with", D, v, compute = TRUE))
}

## A column with the value `value` on every row of `like` (a column, or a
## design: its rows).
xf_const <- function(like, value) {
    if (inherits(like, "xtx_remote")) return(drop(like %*% numeric(ncol(like))) + value)
    if (xf_is_column(like)) return(xf_ifelse(is.na(like), value, value))
    rep(as.double(value), NROW(like))
}

## Sums over the rows of several columns (one query remotely): a number per
## argument, NA when a value is missing. A number is a constant column (as
## many rows as the other arguments).
xf_sums <- function(...) {
    args <- list(...)
    if (any(vapply(args, xf_is_column, NA))) {
        return(unname(XtX::design_statistic(unname(args), "sum")))
    }
    n <- max(vapply(args, length, 1L))
    vapply(args, function(v) if (length(v) == 1L) as.double(v) * n else sum(as.double(v)), 0)
}

## 1 where a condition is TRUE, 0 elsewhere (also where it is missing), to
## sum; with negate, 1 where it is not TRUE.
xf_count <- function(cond, negate = FALSE) {
    if (!xf_is_column(cond)) {
        if (anyNA(cond)) cond <- !is.na(cond) & cond
        return(if (negate) !cond else cond)
    }
    if (negate) xf_ifelse(cond, 0, 1, missing = 1) else xf_ifelse(cond, 1, 0, missing = 0)
}

## The memory of a remote fit outside R: with the allocator of glibc (Linux),
## the blocks that DuckDB allocates and frees in a scan come, after the
## first ones, from the heap rather than from mmap, and the heap does not
## shrink. With the option xtx.malloc_mmap_threshold (bytes; 131072,
## glibc's initial threshold), applied at each remote fit, allocations of
## that size or more come from mmap and return to the system when freed.
## It holds for the whole R process, which is the user's call.
xf_malloc_tune <- function() {
    b <- getOption("xtx.malloc_mmap_threshold")
    if (is.null(b)) return(invisible(FALSE))
    if (!checkmate::test_count(b) || b > .Machine$integer.max)
        stop("Option `xtx.malloc_mmap_threshold` must be a count of bytes.", call. = FALSE)
    invisible(.Call(C_xf_malloc_mmap_threshold, as.integer(b)))
}
