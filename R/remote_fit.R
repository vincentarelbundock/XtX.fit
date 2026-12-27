## The fit-specific side of remote data: the documentation of remote fits,
## the arguments of remote data a fit takes in `...`, and the offsets of new
## remote data for predictions. The input stage is xf_problem()
## (problem.R).

#' Fitting models on remote data
#'
#' [lm_xtx()] and [glm_xtx()] fit remote data (a DuckDB table or view, or
#' Parquet files; see *Remote data* in [XtX::design_matrix()]) with the same
#' arguments and methods as data in memory. The data stay in the database:
#' the fits run on the remote products of 'XtX'. A fit takes the remote data
#' and a formula; a remote design made with [XtX::design_matrix()] is not
#' fitted directly.
#'
#' @name remote_fits
#' @section Arguments:
#' `lm_xtx(y ~ x + f, con, table = "flights", weights = w, subset = year > 2000)`.
#' The response, `offset()` terms, `weights`, `offset` and `subset` are R
#' expressions over the columns of the remote data, evaluated by `with()` of
#' 'XtX' (see *Remote columns* in [XtX::design_methods]): in SQL where they
#' have a translation, otherwise in R, batch by batch, into a temporary
#' table. A string is the name of a column, and a `DBI::SQL()` expression is
#' SQL. `...` takes `table`, `engine` and `chunk_size`, as in
#' [XtX::design_matrix()]. The rows used are those where no model variable,
#' response, weight or offset is missing and where `subset` is `TRUE`;
#' `na.action` can be [na.omit()] (the default) or [na.fail()].
#'
#' @section Results:
#' Coefficients, covariance, residual standard error, degrees of freedom,
#' `logLik()`, `AIC()`, `BIC()` and `summary()` are those of [lm()] or
#' [glm()] on the same rows, up to rounding. Each iteration of a GLM
#' computes its products in the database.
#'
#' Results with one value per row are remote columns of 'XtX', lazy SQL
#' expressions over the rows of the fit's design (or of the design of
#' `newdata`): `fitted()`, `residuals()` and `predict()` (with `se.fit =
#' TRUE` or intervals, a list of such columns). Read them with
#' `as.vector()`, with columns of the data that identify the rows with
#' `as.data.frame(col, keep = "id")`, or store them with `with(D, col,
#' compute = "table")`, where `D` is `fit$data$design` (or the design of
#' `newdata`).
#'
#' @section Differences from in-memory fits:
#' * Factor levels are learned from the rows with complete model variables,
#'   before `subset` and missing responses, weights or offsets drop rows,
#'   and every declared level of an `ENUM` column is kept. A level that no
#'   row of the fit has then gives an aliased (`NA`) coefficient, where
#'   `lm()` and `glm()` drop the level. The fitted values are the same.
#' * `fit$xlevels` is `NULL`; `fit$spec` holds the encoding for new data.
#' * At most one of the expressions of a fit (response, weights, offset,
#'   subset) can be one without a SQL translation, evaluated in R. With
#'   `engine = "sql"`, such an expression is an error.
#' * `na.action` is `na.omit` or `na.fail`.
#' * Results with one value per row are remote columns (see *Results*).
#'
#' @section Memory:
#' A remote fit keeps the rows in the database. GLM iterations use
#' lazy SQL projections for the working columns, so successive queries
#' reread the source without keeping a temporary table per iteration.
#' On Linux, the allocator of
#' glibc keeps memory that DuckDB has freed (several hundred MB after one
#' scan of a large Parquet file). Setting
#' `options(xtx.malloc_mmap_threshold = 131072)` before the fit (or the
#' environment variable `MALLOC_MMAP_THRESHOLD_=131072` before R starts)
#' returns it to the system; it applies to the whole R session.
#' @examples
#' if (requireNamespace("duckdb", quietly = TRUE)) {
#'     con <- DBI::dbConnect(duckdb::duckdb())
#'     set.seed(1)
#'     d <- data.frame(x = rnorm(500), f = gl(5, 100))
#'     d$y <- d$x + as.integer(d$f) + rnorm(500)
#'     d$k <- rpois(500, exp(0.3 * d$x))
#'     DBI::dbWriteTable(con, "d", d)
#'     fit <- lm_xtx(y ~ x + f, con, table = "d")
#'     all.equal(coef(fit), coef(lm(y ~ x + f, d)))
#'     summary(fit)
#'     pois <- glm_xtx(k ~ x + f, poisson, con, table = "d")
#'     all.equal(coef(pois), coef(glm(k ~ x + f, poisson, d)))
#'     head(as.vector(fitted(pois)))
#'     DBI::dbDisconnect(con)
#' }
NULL

## The arguments of remote data that a fit on a formula takes in `...`
## (those xf_problem() accepts in `dots`).
xf_remote_keys <- c("table", "engine", "chunk_size")

## The arguments in `...` of a fit on a formula, as a named list: those of
## remote data (xf_remote_keys) evaluated, the others NULL, unevaluated, for
## the check of unknown arguments (xf_problem(); so that glm_xtx(subset = x
## > 0) reports `subset`, not that `x` is not found).
xf_dots <- function(...) {
    n <- ...length()
    nm <- ...names() %||% rep("", n)
    out <- vector("list", n)
    names(out) <- nm
    for (i in which(nm %in% xf_remote_keys)) out[i] <- list(...elt(i))
    out
}

## The offsets of new remote data D for a fit: offset() terms of the design
## and the `offset` argument of the fit, as a column of D, or NULL.
xf_remote_new_offset <- function(object, D) {
    tt <- stats::terms(object$spec)
    vars <- attr(tt, "variables")
    exprs <- lapply(attr(tt, "offset"), function(i) vars[[i + 1L]][[2L]])
    if (!is.null(object$offset_call)) exprs <- c(exprs, list(object$offset_call))
    if (!length(exprs)) return(NULL)
    env <- object$env %||% environment(object$terms) %||% globalenv()
    Reduce(`+`, lapply(exprs, function(e) xf_remote_eval(D, e, env)))
}
