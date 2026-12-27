## Linear models fitted on a design_matrix, without the dense matrix.
##
## The fitting code uses 'XtX' only through its exports: design_matrix(),
## design_matrices(),
## base generics on designs and columns (`%*%`, qr(), arithmetic, sum(),
## with(), ...) and design_statistic(). The layers:
##
##  * xf_problem():  design, response, weights and offset, as lm() and
##                   glm() extract them (problem.R);
##  * xf_check():    checks of the response, weights and offset;
##  * xf_wls():      a weighted least squares fit (wls.R);
##  * xf_fit():      the fit object, for the methods (methods.R);
##  * xf_spec():     the design specification kept for predictions.

#' Linear models without the model matrix
#'
#' `lm_xtx()` fits a linear model by least squares, like [stats::lm()],
#' without forming the dense model matrix. Given a [XtX::design_matrix()]
#' and a response `y` instead of a formula and data, it fits that design,
#' like [stats::lm.fit()].
#'
#' **Method.** The fit is the QR decomposition of the design of 'XtX'
#' (see `qr()` in [XtX::design_methods]), computed from factor codes and
#' numeric variables, with the rows scaled by the square roots of the
#' weights. Columns are aliased (their coefficient is `NA`) by the rule of
#' `lm()`, with tolerance `tol`. The residual sum of squares comes from one
#' more pass over the rows. Results agree with those of `lm()` up to
#' floating point rounding.
#'
#' **What is kept.** The fit keeps the coefficients, their unscaled
#' covariance, the residual and explained sums of squares, and the design
#' specification, which [predict()] applies to `newdata`. Per-row residuals
#' and fitted values are not stored: with `model = TRUE` (the default, as in
#' [lm()]) the fit keeps its design matrix, response, weights and offset,
#' and [residuals()], [fitted()] and `predict()` without `newdata`
#' recompute them (one product with the design). With `model = FALSE` these
#' need `newdata`. The model frame is not kept: [model.frame()] builds it
#' again from the data of the call, which must still be available and
#' unchanged (as for `lm(model = FALSE)`).
#'
#' **Methods.** [coef()], [vcov()] (with `NA` rows and columns for aliased
#' coefficients, as `vcov(lm_fit)`), [sigma()], [df.residual()], [nobs()],
#' [deviance()] (the weighted residual sum of squares), [logLik()] (hence
#' [AIC()] and [BIC()]), [formula()], [terms()], [model.frame()],
#' [residuals()], [fitted()], [predict()], `print()`, [summary()] (a
#' coefficient table, R-squared and F statistic, as `summary.lm()`) and
#' [update()].
#'
#' **Differences with `lm()`.** Multivariate responses and `method =
#' "model.frame"` are not supported. The result is not an `lm` object: it
#' has no `qr`, `effects`, `assign` or `residuals` components, so functions
#' that expect those (such as `plot.lm()` or `anova.lm()`) do not apply.
#' In `predict()`, aliased coefficients count as zero, and predictions on
#' new data that are not estimable from a rank-deficient fit are `NA`, with
#' a warning (`rankdeficient = "NAwarn"` of `predict.lm()`). Prediction
#' intervals use the variance `sigma^2 / w` at the training rows of a
#' weighted fit and `sigma^2` for new observations, with the warnings of
#' `predict.lm()`; its `weights`, `pred.var` and `scale` arguments are not
#' supported.
#'
#' **Remote data.** `lm_xtx()` also fits remote data (a DuckDB table or
#' Parquet files), with the same arguments and methods; see [remote_fits].
#'
#' @param formula A model formula, as in [stats::lm()], or a
#'   [XtX::design_matrix()] (then give the response as `y`).
#' @param data,subset,weights,na.action,offset,contrasts As in [stats::lm()]
#'   (`na.action`: `na.omit`, `na.exclude`, `na.fail` or `na.pass` in memory;
#'   `na.omit` for remote data). With a design matrix, `weights` and `offset`
#'   are numeric vectors with one value per row, and `data`, `subset`,
#'   `na.action` and `contrasts` do not apply. `data` can also be remote (a
#'   DuckDB connection with `table`, or Parquet paths); `weights`, `offset`
#'   and `subset` are then R expressions over its columns (see
#'   [remote_fits]).
#' @param y With a design matrix as first argument, the numeric response,
#'   one value per row.
#' @param tol The tolerance for detecting aliased columns, as in
#'   [stats::lm.fit()].
#' @param model Keep the design matrix, response, weights and offset, for
#'   [residuals()], [fitted()] and `predict()` without `newdata`.
#' @param optimizer Optional method name or list of `method`, `penalty` and
#'   `control` arguments for [optimize_xtx()]. Use `optimizer = "reduce"` for
#'   Cholesky fitting in memory or over remote batches, with covariance
#'   for unpenalized likelihood fits. The optimizer uses its own
#'   tolerances and does not retain a model frame.
#' @param ... For remote data (a DuckDB connection or Parquet paths as
#'   `data`, or as `newdata` in `predict()`): `table`, `engine` and
#'   `chunk_size`, as in [XtX::design_matrix()]. Otherwise not used.
#' @return With `optimizer`, the result of [optimize_xtx()]. Otherwise,
#' an object of class `c("xtx_lm", "xtx_fit")`: a list with, among
#'   others, `coefficients`, `sigma`, `df.residual`, `nobs`, `rank`,
#'   `cov.unscaled` (the inverse of `X'WX` on the columns kept, `NA` for
#'   aliased columns), `rss`, `spec` (the design specification), `call` and
#'   `terms`.
#' @examples
#' set.seed(1)
#' d <- data.frame(y = rnorm(1000), x = rnorm(1000),
#'                 f = factor(sample(letters[1:5], 1000, TRUE)))
#' fit <- lm_xtx(y ~ x * f, d)
#' all.equal(coef(fit), coef(lm(y ~ x * f, d)))
#' all.equal(vcov(fit), vcov(lm(y ~ x * f, d)))
#' summary(fit)
#' predict(fit, newdata = d[1:3, ])
#'
#' ## a design matrix and a response, as lm.fit()
#' X <- XtX::design_matrix(~ x * f, d)
#' fit <- lm_xtx(X, y = d$y)
#' all.equal(coef(fit), coef(lm(y ~ x * f, d)))
#' @export
lm_xtx <- function(formula, data, subset, weights, na.action, offset,
                   contrasts = NULL, tol = 1e-7, model = TRUE, y = NULL, ..., optimizer = NULL) {
    ## argument checks (checks.R)
    design <- xf_is_design(formula)
    xf_check_call(design, c(data = !missing(data), subset = !missing(subset), na.action = !missing(na.action),
                            contrasts = !is.null(contrasts)), y, ...)
    if (!design && !missing(na.action)) xf_check_na(na.action)
    xf_check_fit_args(model, tol)
    cl <- match.call()
    data <- if (missing(data)) NULL else data
    ## the design and the columns of a data frame, remote data or a design
    ## matrix (problem.R)
    P <- xf_problem(cl, parent.frame(), formula, data, contrasts, xf_dots(...), frame = environment())
    cols <- P$cols
    if (!is.null(optimizer)) return(xo_fit(P, "least_squares", NULL, optimizer))
    xf_fit(xf_lm(P$x, cols$y, cols$w, cols$off, tol, intercept = P$intercept), P, cl, model, "xtx_lm")
}

## The fit object of lm_xtx() and glm_xtx(): the fields of its estimator
## (`est`) and what every fit keeps from its input stage P (xf_problem()),
## for its methods (methods.R): the call, the terms, contrasts and factor
## levels, the environment of the formula and the `offset` argument (for
## the offsets of new data), the design specification (for the design of
## new data), the na.action and, in memory, the model.frame() call.
##
## `data`, the rows of the fit: its design and, as columns, the response,
## weights and offset. A fit of a data frame keeps them with `model`; the
## data of a remote fit stay in the database, and a design given as such has
## no data to build them again from: those are always kept.
xf_fit <- function(est, P, call, model, class) {
    x <- P$x
    cols <- P$cols
    kept <- list(call = call, terms = P$terms, contrasts = P$contrasts, xlevels = P$xlevels, env = P$env,
                 offset_call = P$offset_call, spec = xf_spec(x), na.action = P$na.action,
                 frame_call = P$frame_call)
    fit <- c(est, Filter(Negate(is.null), kept))
    if (model || is.null(P$frame_call)) fit$data <- list(design = x, y = cols$y, weights = cols$w, offset = cols$off)
    class(fit) <- c(class, "xtx_fit")
    fit
}

## The error of a weight that is missing or negative, for every kind of
## fit; a weight that is infinite is "NA/NaN/Inf in 'weights'".
xf_weights_msg <- "missing or negative weights not allowed"

## The checks of the response, weights and offset, as lm.wfit() makes them,
## and the sums a fit needs, in one pass (one query remotely): list(z, the
## response minus the offset; nobs, the number of observations: the rows
## with a weight that is not zero; sumlogw, the sum of their log weights).
xf_check <- function(n, y, weights, offset) {
    if (n == 0L) stop("0 (non-NA) cases", call. = FALSE)
    z <- if (is.null(offset)) y else y - offset
    w <- weights
    weighted <- !is.null(w)
    ## (the last two are read only once no weight is missing or negative: a
    ## negative weight is an error, without the warning of its logarithm)
    s <- xf_sums(xf_count(!is.finite(z)),
                 if (weighted) xf_count(!(!is.na(w) & w >= 0)) else 0,
                 if (weighted) xf_count(is.infinite(w)) else 0,
                 if (weighted) xf_count(w != 0) else 1,
                 if (weighted) xf_ifelse(w > 0, suppressWarnings(log(w)), 0) else 0)
    if (s[1L] > 0) stop("NA/NaN/Inf in 'y'", call. = FALSE)
    if (s[2L] > 0) stop(xf_weights_msg, call. = FALSE)
    if (s[3L] > 0) stop("NA/NaN/Inf in 'weights'", call. = FALSE)
    if (s[4L] == 0) stop("0 (non-NA) cases", call. = FALSE)
    list(z = z, nobs = if (weighted) s[4L] else n, sumlogw = if (weighted) s[5L] else 0)
}

## A least squares fit of z (response minus offset) on x with weights w.
xf_lm <- function(x, y, weights = NULL, offset = NULL, tol = 1e-7, intercept = TRUE) {
    n <- nrow(x)
    ck <- xf_check(n, y, weights, offset)
    nobs <- ck$nobs
    ## integers, as in lm() (remote counts are doubles)
    if (is.double(nobs) && nobs < .Machine$integer.max) nobs <- as.integer(nobs)
    out <- xf_wls(x, ck$z, weights, tol, intercept)
    out$df.residual <- nobs - out$rank
    ## as many observations as coefficients: the fit is exact, and what is
    ## left of the residuals is rounding (lm() gives exact zeros)
    if (out$df.residual == 0L) out$rss <- 0
    out$sigma <- sqrt(out$rss / out$df.residual)
    out$nobs <- nobs
    out$sumlogw <- ck$sumlogw
    out$weighted <- !is.null(weights)
    out$rows <- n
    out
}

## The design specification for predictions on new data (NULL when the
## design cannot be reused, such as a dense design).
xf_spec <- function(x) {
    tryCatch(design_matrix(x, output = "plan"), error = function(e) NULL)
}
