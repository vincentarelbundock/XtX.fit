## The methods of the fits, written once for linear models and GLMs.
##
## A fit is a list of class "xtx_lm" or "xtx_glm" (after it "xtx_fit", on
## which most methods dispatch), built by xf_fit() (lm.R). What the methods
## read:
##  * `coefficients` (named by the columns of the design; NA where aliased),
##    `rank`, `df.residual`, `nobs` (the observations) and `rows` (the rows
##    of the data the fit started from);
##  * the covariance: `cov.unscaled`, that of the last least squares
##    problem without its scale;
##  * a linear model: `rss`, `sigma`, `sumlogw` and `mss`; a GLM: `family`,
##    `deviance`, `null.deviance`, `aic`, `pearson` and `iter`;
##  * `data`: the rows of the fit (its design and, as columns, the response,
##    the weights and the offset), for results with
##    one value per row; `spec`, the design specification, for new data.

## ---- accessors ---------------------------------------------------------------

#' @export
coef.xtx_fit <- function(object, ...) object$coefficients

#' @export
nobs.xtx_fit <- function(object, ...) object$nobs

#' @export
df.residual.xtx_fit <- function(object, ...) object$df.residual

## (a linear model: the weighted residual sum of squares)
#' @export
deviance.xtx_fit <- function(object, ...) object$deviance %||% object$rss

#' @export
sigma.xtx_lm <- function(object, ...) object$sigma

#' @export
family.xtx_glm <- function(object, ...) object$family

#' @export
formula.xtx_fit <- function(x, ...) x$formula %||% if (!is.null(x$terms)) stats::formula(x$terms)

#' @export
terms.xtx_fit <- function(x, ...) {
    if (is.null(x$terms)) stop("The fit has no terms: it was not fitted from a formula.", call. = FALSE)
    x$terms
}

#' @export
model.frame.xtx_fit <- function(formula, ...) {
    ## (the fit keeps no frame: it is built again from the data of the call,
    ## as model.frame.lm() does for a fit with `model = FALSE`)
    if (is.null(formula$frame_call))
        stop("The fit has no model frame: it was not fitted on a data frame.", call. = FALSE)
    eval(formula$frame_call, formula$env)
}

## ---- covariance ----------------------------------------------------------------

## The dispersion of a GLM, as summary.glm() computes it (with its
## warning): list(value, est (whether it is estimated)).
xf_glm_dispersion <- function(object, warn = TRUE) {
    fam <- object$family
    if (!is.null(fam$dispersion) && !is.na(fam$dispersion)) return(list(value = fam$dispersion, est = FALSE))
    if (fam$family %in% c("poisson", "binomial")) return(list(value = 1, est = FALSE))
    df.r <- object$df.residual
    if (df.r > 0) {
        if (warn && isTRUE(object$zero_weights))
            warning("observations with zero weight not used for calculating dispersion", call. = FALSE)
        return(list(value = object$pearson / df.r, est = TRUE))
    }
    list(value = NaN, est = TRUE)
}

## The scale of the covariance of a fit: list(value (the residual variance
## of a linear model; the dispersion of a GLM, or `dispersion` when given),
## est (whether it is estimated: tests are then t tests), adj (for a GLM
## with FE, fixest's small sample correction of the iid covariance,
## (n - 1) / (n - K) with K the slopes and the FE parameters)).
xf_dispersion <- function(object, dispersion = NULL) {
    if (is.null(object$family)) return(list(value = object$sigma^2, est = TRUE, adj = 1))
    d <- if (is.null(dispersion)) xf_glm_dispersion(object) else list(value = dispersion, est = FALSE)
    n <- object$nobs
    d$adj <- 1
    d
}

## The covariance of the coefficients: the unscaled covariance `U` times the scale `d` (xf_dispersion()).
xf_vcov <- function(object, d = xf_dispersion(object), U = object$cov.unscaled) {
    U * (d$value * d$adj)
}

#' @export
vcov.xtx_fit <- function(object, complete = TRUE, ...) {
    V <- xf_vcov(object)
    if (!complete) {
        keep <- !is.na(object$coefficients)
        V <- V[keep, keep, drop = FALSE]
    }
    V
}

## (the FE parameters count; so does a dispersion that is estimated)
#' @export
logLik.xtx_fit <- function(object, ...) {
    k <- object$rank
    if (is.null(object$family)) {
        N <- object$nobs
        val <- 0.5 * (object$sumlogw - N * (log(2 * pi) + 1 - log(N) + log(object$rss)))
        return(structure(val, nall = N, nobs = N, df = k + 1L, class = "logLik"))
    }
    d <- object$family$dispersion
    if (if (is.null(d)) object$family$family %in% c("gaussian", "Gamma", "inverse.gaussian") else is.na(d)) k <- k + 1L
    structure(k - object$aic / 2, nobs = object$rows, df = k,
              class = "logLik")
}

## ---- summary and print -----------------------------------------------------------

## The coefficient table (t tests when the scale is estimated, z tests
## otherwise), with what print() shows around it: for a linear model the
## R-squared of summary.lm(), for a GLM the dispersion.
#' @export
summary.xtx_fit <- function(object, dispersion = NULL, ...) {
    est <- object$coefficients
    aliased <- is.na(est)
    d <- xf_dispersion(object, dispersion)
    U <- object$cov.unscaled
    V <- xf_vcov(object, d, U)
    se <- sqrt(diag(V)[!aliased])
    stat <- est[!aliased] / se
    df <- object$df.residual
    coefs <- cbind(est[!aliased], se, stat, if (d$est) 2 * stats::pt(-abs(stat), df) else 2 * stats::pnorm(-abs(stat)))
    colnames(coefs) <- c("Estimate", "Std. Error", if (d$est) c("t value", "Pr(>|t|)") else c("z value", "Pr(>|z|)"))
    kept <- c("call", "terms", "family", "deviance", "aic", "contrasts", "df.residual", "null.deviance", "df.null",
              "iter", "na.action", "rows", "nobs", "sigma")
    ans <- c(object[intersect(kept, names(object))],
             list(coefficients = coefs, aliased = aliased, df = c(object$rank, object$df.residual, length(est)),
                  cov.unscaled = U, cov.scaled = V),
             if (is.null(object$family)) xf_r2(object) else list(dispersion = d$value))
    class(ans) <- paste0("summary.", class(object))
    ans
}

## The R-squared of a linear model: as summary.lm(), with the F statistic;
## with FE, as fixest (around the mean, and within the FE).
xf_r2 <- function(object) {
    rss <- object$rss
    n <- object$nobs
    rdf <- object$df.residual
    int <- as.integer(object$intercept)
    p <- object$rank
    if (p == int) return(list(r.squared = 0, adj.r.squared = 0))
    mss <- object$mss
    r2 <- mss / (mss + rss)
    list(r.squared = r2, adj.r.squared = 1 - (1 - r2) * ((n - int) / rdf),
         fstatistic = c(value = (mss / (p - int)) / (rss / rdf), numdf = p - int, dendf = rdf))
}

## 1234567 as "1,234,567" (counts in printed output)
xf_fmt_count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

## What a fit or its summary ran on, under its call: the rows deleted for
## missing values.
xf_print_header <- function(x) {
    if (!is.null(x$call)) cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n", sep = "")
    cat("\n")
    if (nzchar(mess <- stats::naprint(x$na.action))) cat("(", mess, ")\n", sep = "")
}

#' @export
print.xtx_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    xf_print_header(x)
    if (length(x$coefficients)) {
        cat("\nCoefficients:\n")
        print.default(format(x$coefficients, digits = digits), print.gap = 2L, quote = FALSE)
    } else {
        cat("\nNo coefficients\n")
    }
    if (!is.null(x$family)) {
        cat("\nDegrees of Freedom:", x$df.null, "Total (i.e. Null); ", x$df.residual, "Residual\n")
        cat("Null Deviance:\t   ", format(signif(x$null.deviance, digits)),
            "\nResidual Deviance:", format(signif(x$deviance, digits)), "\tAIC:", format(signif(x$aic, digits)))
    }
    cat("\n")
    invisible(x)
}

#' @export
print.summary.xtx_fit <- function(x, digits = max(3L, getOption("digits") - 3L),
                                  signif.stars = getOption("show.signif.stars"), ...) {
    xf_print_header(x)
    ## the coefficient table, with rows of NA for aliased coefficients, as
    ## print.summary.lm() prints it
    nsing <- sum(x$aliased)
    coefs <- x$coefficients
    if (length(x$aliased) == 0L) {
        cat("\nNo Coefficients\n")
    } else {
        if (nsing > 0L) {
            cn <- names(x$aliased)
            coefs <- matrix(NA_real_, length(cn), 4L, dimnames = list(cn, colnames(x$coefficients)))
            coefs[!x$aliased, ] <- x$coefficients
        }
        cat("\nCoefficients:", if (nsing > 0L) sprintf(" (%d not defined because of singularities)", nsing), "\n", sep = "")
        stats::printCoefmat(coefs, digits = digits, signif.stars = signif.stars, na.print = "NA", ...)
    }
    if (is.null(x$family)) {
        cat("\nResidual standard error:", format(signif(x$sigma, digits)), "on", x$df[2L], "degrees of freedom\n")
        within <- x$within.r.squared
        f <- x$fstatistic
        if (!is.null(within) || !is.null(f))
            cat("Multiple R-squared: ", formatC(x$r.squared, digits = digits),
                if (is.null(within)) ",\tAdjusted R-squared: " else ",\tWithin R-squared: ",
                formatC(within %||% x$adj.r.squared, digits = digits))
        if (!is.null(f))
            cat("\nF-statistic:", formatC(f[1L], digits = digits), "on", f[2L], "and", f[3L], "DF,  p-value:",
                format.pval(stats::pf(f[1L], f[2L], f[3L], lower.tail = FALSE), digits = digits))
        cat("\n")
    } else {
        cat("\n(Dispersion parameter for ", x$family$family, " family taken to be ", format(x$dispersion), ")\n\n",
            apply(cbind(paste(format(c("Null", "Residual"), justify = "right"), "deviance:"),
                        format(unlist(x[c("null.deviance", "deviance")]), digits = max(5L, digits + 1L)),
                        " on", format(unlist(x[c("df.null", "df.residual")])), " degrees of freedom\n"),
                  1L, paste, collapse = " "),
            "AIC: ", format(x$aic, digits = max(4L, digits + 1L)), "\n\n",
            "Number of Fisher Scoring iterations: ", x$iter, "\n", sep = "")
    }
    cat("\n")
    invisible(x)
}

## ---- results with one value per row -------------------------------------------------

## The rows a method works on, with their linear predictor: those of the
## fit (`newdata` NULL: the data it kept, with the response `y` and the
## weights `w`) or those of new data (a data frame, or remote data with the
## `table`, `engine` and `chunk_size` of `dots`). Returns list(x
## (the design), xb (the linear predictor without the offset), eta (with
## it), off, y, w, na_act). `what`: the caller, for the error of a fit
## without its data. One description for both backends.
xf_rows <- function(object, newdata = NULL, na.action = stats::na.pass, dots = list(), what, uncertainty = FALSE) {
    if (is.null(newdata)) {
        if (length(dots)) stop("Unknown arguments: ", paste(names(dots), collapse = ", "), call. = FALSE)
        if (!is.null(object$linear.predictors)) {
            if (uncertainty)
                stop("This fit keeps no design. Supply `newdata` for prediction standard errors.", call. = FALSE)
            return(list(eta = object$linear.predictors, mu = object$fitted.values, y = object$y,
                        w = object$prior.weights, na_act = object$na.action, row_names = object$row.names))
        }
        d <- object$data
        if (is.null(d))
            stop(sprintf("%s needs the fit's data: refit with `model = TRUE`, or use `predict(fit, newdata)`.", what),
                 call. = FALSE)
        r <- list(x = d$design, off = d$offset, y = d$y, w = d$weights, na_act = object$na.action)
    } else {
        nd <- xf_newdata(object, newdata, na.action, dots)
        r <- list(x = nd$D, off = nd$off)
    }
    x <- r$x
    b <- unname(object$coefficients)
    b[is.na(b)] <- 0
    if (!ncol(x)) {
        r$xb <- xf_const(x, 0)
        if (uncertainty) r$variance <- r$xb
    } else if (uncertainty) {
        V <- object$cov.unscaled
        V[is.na(V)] <- 0
        # Prediction with na.pass must retain incomplete rows. Prepared
        # designs require finite entries, so use the ordinary products there.
        z <- tryCatch(XtX::design_products(x, b, V = V, outputs = c("xb", "diag_xvxt")),
                      error = function(e) {
                          if (inherits(x, "xtx_remote") || (nrow(x) && XtX::design_finite(x))) stop(e)
                          NULL
                      })
        if (is.null(z)) {
            r$xb <- xf_mult(x, b)
            r$variance <- quadratic_diagonal(x, V)
        } else {
            r$xb <- z$xb
            r$variance <- z$diag_xvxt
        }
    } else r$xb <- xf_mult(x, b)
    if (!is.null(newdata)) r$xb <- xf_estimable(object, x, r$xb)
    r$eta <- if (is.null(r$off)) r$xb else r$xb + r$off
    r
}

## A result with one value per row of the rows `r` (xf_rows()): the column
## `value` of `cols`, in memory named by the rows of the design and padded
## by pad(na.action) (napredict(), or naresid() for residuals); remotely
## the remote column itself.
xf_output <- function(r, cols, value = ".fitted", pad = stats::napredict) {
    v <- cols[[value]]
    if (xf_is_column(v)) return(v)
    if (is.null(r$x)) {
        names(v) <- r$row_names
        return(pad(r$na_act, v))
    }
    xf_na_pad(r$na_act, v, r$x, pad)
}

## The residuals of a linear model on the rows `r`: the response less the
## offset, less the linear predictor without it (an offset far from zero
## then costs the residuals no accuracy).
xf_lm_resid <- function(r) (if (is.null(r$off)) r$y else r$y - r$off) - r$xb

## The design of new data for the predictions of a fit, with its offset
## (offset() terms and the `offset` argument of the fit, evaluated on the
## new rows, as predict.lm() evaluates them): list(D, off).
xf_newdata <- function(object, newdata, na.action = stats::na.pass, dots = list()) {
    if (is.null(object$spec)) stop("This design cannot be applied to new data.", call. = FALSE)
    if (xf_is_remote_data(newdata)) {
        D <- do.call(design_matrix, c(list(object$spec, newdata, na.action = na.action), dots))
        xf_remote_init(D)
        return(list(D = D, off = xf_remote_new_offset(object, D)))
    }
    if (length(dots)) stop("Unknown arguments: ", paste(names(dots), collapse = ", "), call. = FALSE)
    D <- design_matrix(object$spec, newdata, na.action = na.action)
    list(D = D, off = xf_new_offset(object, newdata, D))
}

## The offset of new data: offset() terms of the formula and the `offset`
## argument of the call, evaluated on `newdata` as predict.lm() evaluates
## them, for the rows of `D`, the design of `newdata` (which can omit rows
## with missing values).
xf_new_offset <- function(object, newdata, D) {
    tt <- object$terms
    if (is.null(tt)) return(NULL)
    off <- NULL
    env <- environment(tt)
    vars <- attr(tt, "variables")
    for (i in attr(tt, "offset")) {
        o <- eval(vars[[i + 1L]], newdata, env)
        off <- if (is.null(off)) o else off + o
    }
    if (!is.null(object$offset_call)) {
        o <- eval(object$offset_call, newdata, object$env %||% env)
        off <- if (is.null(off)) o else off + o
    }
    if (is.null(off)) return(NULL)
    off <- as.vector(off)
    n <- nrow(D)
    if (length(off) != n) {
        ## rows omitted by na.action: keep the offsets of the rows of D,
        ## which carry the row names of newdata
        rn <- if (is.data.frame(newdata)) row.names(newdata) else as.character(seq_along(off))
        if (length(rn) != length(off))
            stop(gettextf("number of offsets is %d, should equal %d (number of observations)",
                          length(off), n), call. = FALSE)
        off <- off[match(dimnames(D)[[1L]], rn)]
    }
    off
}

## Predictions `eta` on the rows of a new design x from a rank-deficient
## fit: NA, with one warning, where they are not estimable: the rows with a
## component, relative to their norm, in the null space of the design (as
## predict.lm() determines them, with its tolerance), from the basis of
## that null space the fit keeps (`nullspace`). A fit with FE keeps none:
## its predictions are left as they are.
xf_estimable <- function(object, x, eta, tol = 1e-06) {
    p <- length(object$coefficients)
    if (is.null(object$nullspace)) return(eta)
    B <- qr.Q(base::qr(object$nullspace))
    ## (a logical vector in memory, a logical column remotely, where both
    ## products bind together at the first use of the result)
    Xb <- x %*% B
    nonest <- tol * sqrt(quadratic_diagonal(x, diag(1, p))) <= sqrt(rowSums(Xb * Xb))
    if (sum(nonest, na.rm = TRUE) > 0)
        warning("prediction from rank-deficient fit: NAs produced for non-estimable cases", call. = FALSE)
    xf_ifelse(nonest, NA_real_, eta)
}

## (remotely a table: of a linear model, with .fitted and .resid)
#' @export
fitted.xtx_fit <- function(object, ...) {
    r <- xf_rows(object, what = "fitted()")
    if (is.null(object$family)) return(xf_output(r, list(.fitted = r$eta, .resid = xf_lm_resid(r))))
    xf_output(r, list(.fitted = r$mu %||% xf_column_family(object$family)$linkinv(r$eta)))
}

## (remotely the remote design with the columns .fitted and .resid, which
## can scale its rows)
#' @export
residuals.xtx_lm <- function(object, ...) {
    r <- xf_rows(object, what = "residuals()")
    xf_output(r, list(.fitted = r$eta, .resid = xf_lm_resid(r)), ".resid", stats::naresid)
}

#' @export
residuals.xtx_glm <- function(object, type = c("deviance", "pearson", "working", "response"), ...) {
    type <- match.arg(type)
    r <- xf_rows(object, what = "residuals()")
    cf <- xf_column_family(object$family)
    y <- r$y
    w <- r$w
    mu <- r$mu %||% cf$linkinv(r$eta)
    res <- switch(type,
                  deviance = if (object$df.residual > 0) {
                      ## (a NaN deviance stays NaN, as in R)
                      dd <- sqrt(xf_pmax(cf$dev(y, mu, w), 0))
                      xf_ifelse(y > mu, dd, -dd)
                  } else 0 * mu,
                  pearson = (y - mu) * sqrt(w) / sqrt(cf$variance(mu)),
                  working = object$residuals %||% ((y - mu) / cf$mu.eta(r$eta)),
                  response = y - mu)
    xf_output(r, list(.fitted = mu, .resid = res), ".resid", stats::naresid)
}

#' @param object A fit of `lm_xtx()`.
#' @param newdata A data frame of new observations, or remote data (a DuckDB
#'   connection with `table`, or Parquet paths). Omitted,
#'   predictions are those of the fit's rows (which need `model = TRUE`).
#'   From a rank-deficient fit, predictions on new data that are not
#'   estimable are `NA`, with a warning.
#' @param se.fit Return standard errors of the predictions?
#' @param interval Type of interval: `"none"`, `"confidence"` or
#'   `"prediction"`.
#' @param level Confidence level of the intervals.
#' @rdname lm_xtx
#' @export
predict.xtx_lm <- function(object, newdata = NULL, se.fit = FALSE,
                           interval = c("none", "confidence", "prediction"), level = 0.95,
                           na.action = stats::na.pass, ...) {
    interval <- match.arg(interval)
    checkmate::assert_flag(se.fit)
    checkmate::assert_number(level, lower = 0, upper = 1)
    r <- xf_rows(object, newdata, na.action, list(...), "predict() without `newdata`",
                 uncertainty = se.fit || interval != "none")
    fit <- r$eta
    cols <- list(.fitted = fit)
    if (!se.fit && interval == "none") return(xf_output(r, cols))
    ## the unscaled covariance with aliased rows and columns zeroed, then the
    ## residual variance (NaN for a saturated fit, as in predict.lm())
    x <- r$x
    res_var <- object$sigma^2
    se <- sqrt(r$variance * res_var)
    if (se.fit) cols$.se.fit <- se
    if (interval != "none") {
        pred_var <- res_var
        if (interval == "prediction") {
            ## the warnings and weights of predict.lm()
            if (is.null(newdata)) {
                warning("predictions on current data refer to _future_ responses\n", call. = FALSE)
                if (!is.null(r$w)) {
                    pred_var <- res_var / r$w
                    warning("assuming prediction variance inversely proportional to weights used for fitting\n",
                            call. = FALSE)
                }
            } else if (object$weighted) {
                warning("Assuming constant prediction variance even though model fit is weighted\n", call. = FALSE)
            }
        }
        hw <- stats::qt((1 - level) / 2, object$df.residual) * if (interval == "confidence") se else sqrt(se^2 + pred_var)
        cols$.lwr <- fit + hw
        cols$.upr <- fit - hw
    }
    ## remotely a list of columns; in memory, the values of predict.lm()
    na_act <- r$na_act
    scale <- list(df = object$df.residual, residual.scale = object$sigma)
    if (xf_is_column(fit)) {
        res <- if (interval != "none") list(fit = fit, lwr = cols$.lwr, upr = cols$.upr) else fit
        return(if (se.fit) c(list(fit = res, se.fit = cols$.se.fit), scale) else res)
    }
    named <- function(v) stats::setNames(v, dimnames(x)[[1L]])
    fit <- named(cols$.fitted)
    res <- stats::napredict(na_act, if (interval != "none") cbind(fit = fit, lwr = cols$.lwr, upr = cols$.upr) else fit)
    if (!se.fit) return(res)
    c(list(fit = res, se.fit = stats::napredict(na_act, named(cols$.se.fit))), scale)
}

#' @param object A fit of `glm_xtx()`.
#' @param newdata A data frame of new observations, or remote data (a DuckDB
#'   connection with `table`, or Parquet paths). Omitted,
#'   predictions are those of the fit's rows (which need `model = TRUE`).
#'   From a rank-deficient fit, predictions on new data that are not
#'   estimable are `NA`, with a warning.
#' @param type `"link"` (the linear predictor) or `"response"` (the fitted
#'   means).
#' @rdname glm_xtx
#' @export
predict.xtx_glm <- function(object, newdata = NULL, type = c("link", "response"),
                            na.action = stats::na.pass, se.fit = FALSE, ...) {
    type <- match.arg(type)
    checkmate::assert_flag(se.fit)
    r <- xf_rows(object, newdata, na.action, list(...), "predict() without `newdata`", uncertainty = se.fit)
    eta <- r$eta
    cf <- xf_column_family(object$family)
    fit <- if (type == "response") r$mu %||% xf_ifelse(!is.na(eta), cf$linkinv(eta), eta) else eta
    pred <- xf_output(r, list(.fitted = fit))
    if (!se.fit) return(pred)
    dispersion <- xf_dispersion(object)$value
    se <- sqrt(r$variance * dispersion)
    if (type == "response") se <- se * abs(xf_glm_mu_eta(cf, eta, fit))
    list(fit = pred, se.fit = xf_output(r, list(.se.fit = se), ".se.fit"),
         residual.scale = sqrt(dispersion))
}
