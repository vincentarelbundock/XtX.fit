## Generalized linear models fitted by iteratively reweighted least squares
## (IRLS) on a design, in memory or remote, with one implementation on the
## exports of 'XtX': the response, weights, linear predictor, fitted means
## and working weights are columns (numeric vectors in memory, remote
## columns of 'XtX' remotely), the family is xf_column_family(), and the
## sums over rows are xf_sums().
##
## One loop (xf_irls()) fits every model. It runs on "units", which give it
## the two operations it needs: the linear predictor at parameters, and the
## weighted least squares step (xf_glm_units(): steps by xf_wls()). The
## null deviance of a fit with an offset refits the intercept alone with
## other units (xf_glm_null()).
##
## The loop is that of glm.fit(): starting values from family$initialize or
## `start`, step halving, the deviance convergence rule and the warnings.

#' Generalized linear models without the model matrix
#'
#' `glm_xtx()` fits a generalized linear model by iteratively reweighted
#' least squares (IRLS), like [stats::glm()], without forming the dense
#' model matrix. It takes a formula and a data frame, a
#' [XtX::design_matrix()] and a response `y` (like [stats::glm.fit()]), or
#' remote data (see [remote_fits]).
#'
#' **Method.** The iterations are those of [glm.fit()]: starting values
#' from `family$initialize` or `start`, a weighted least squares problem at
#' each iteration, solved as [lm_xtx()] solves it (the QR decomposition of
#' 'XtX', with `glm.fit()`'s tolerance `min(1e-7, epsilon / 1000)`), step
#' halving when the deviance is not finite or the fitted values are
#' invalid, the convergence rule `|dev - dev_old| / (|dev| + 0.1) <
#' epsilon`, and the same warnings (non-convergence, boundary, fitted
#' probabilities numerically 0 or 1). The fit reaches the optimum of
#' `glm()`, with the same degrees of freedom and the same aliased
#' coefficients.
#'
#' **Families.** The families of [stats::family]: `binomial`, `poisson`,
#' `gaussian`, `Gamma`, `inverse.gaussian`, `quasibinomial`, `quasipoisson`
#' and `quasi` (with variance `"constant"`, `"mu(1-mu)"`, `"mu"`, `"mu^2"`
#' or `"mu^3"`), with the links `identity`, `log`, `logit`, `probit`,
#' `cloglog`, `cauchit`, `inverse`, `sqrt` and `1/mu^2`. These are the
#' families and links that also have a SQL translation, so that every fit
#' works in memory and on remote data alike; other family objects are an
#' error.
#'
#' **What is kept.** As in [lm_xtx()]: the coefficients, the unscaled
#' covariance of the last weighted least squares problem (as in
#' [summary.glm()]), the deviances, AIC, degrees of freedom, the number of
#' iterations, and, with `model = TRUE`, the design, response, weights and offset, from
#' which [residuals()], [fitted()] and [predict()] are recomputed.
#'
#' **Methods.** [coef()], [vcov()] (`NA` for aliased coefficients, scaled
#' by the dispersion), [summary()] (coefficient table, dispersion, null and
#' residual deviance, AIC, iterations), [predict()] (`type = "link"` or
#' `"response"`), [residuals()] (types `"deviance"`, `"pearson"`,
#' `"working"` and `"response"`), [fitted()], [deviance()],
#' [df.residual()], [nobs()], [logLik()] (hence [AIC()] and [BIC()]),
#' [family()], [formula()], [terms()], [model.frame()], [update()] and
#' `print()`.
#'
#' **Differences with `glm()`.** The result is not a `glm` object: it has
#' no `qr`, `effects`, `residuals`, `fitted.values` or `weights`
#' components, so functions that expect those (such as `anova.glm()` or
#' `plot.lm()`) do not apply. Every option works in memory and on remote
#' data alike; so `subset`, `etastart`, `mustart`, `method`, `x`,
#' `singular.ok = FALSE`, `na.action` other than `na.omit`, `na.exclude` and
#' `na.fail`, and `se.fit` and `type = "terms"` in `predict()` are not
#' supported. The null deviance of a fit with an offset and an intercept is
#' refitted, as `glm()` does (also for a design matrix, where `glm.fit()`
#' would not). Extra arguments do not go to [glm.control()]: give `control
#' = list(maxit = 50)`.
#'
#' @param formula A model formula, as in [stats::glm()], or a
#'   [XtX::design_matrix()] (then give the response as `y`).
#' @param family A family object, function or name, as in [stats::glm()].
#' @param data,weights,na.action,start,offset,contrasts
#'   As in [stats::glm()] (`na.action`: `na.omit`, `na.exclude` or
#'   `na.fail` in memory; `na.omit` or `na.fail` for remote data). With a
#'   design matrix, `weights` and `offset` are numeric vectors with one
#'   value per row, and `data`, `na.action` and `contrasts` do not apply.
#'   For remote data, `weights` and `offset` are R expressions over the
#'   columns, as in [lm_xtx()].
#' @param control A list of arguments of [stats::glm.control()].
#' @param model Keep the design matrix, response, weights and offset, for
#'   [residuals()], [fitted()] and [predict()] without `newdata`.
#' @param y With a design matrix as first argument, the response: a numeric
#'   vector, a factor, or a two-column matrix of successes and failures (as
#'   in [glm.fit()]).
#' @param optimizer Optional method name or list of `method`, `penalty` and
#'   `control` arguments for [optimize_xtx()]. Use `optimizer = "reduce"` for
#'   Cholesky fitting in memory or over remote batches, with covariance
#'   for unpenalized likelihood fits. The optimizer uses its own
#'   tolerances and does not retain a model frame.
#' @param ... For remote data: `table`, `engine` and `chunk_size`, as in
#'   [XtX::design_matrix()]. Otherwise not used.
#' @return With `optimizer`, the result of [optimize_xtx()]. Otherwise,
#' an object of class `c("xtx_glm", "xtx_fit")`: a list with, among
#'   others, `coefficients`, `deviance`, `null.deviance`, `aic`, `iter`,
#'   `converged`, `boundary`, `df.residual`, `df.null`, `nobs`, `rank`,
#'   `cov.unscaled`, `family`, `spec`, `call` and `terms`.
#' @examples
#' set.seed(1)
#' n <- 2000
#' d <- data.frame(x = rnorm(n), f = factor(sample(letters[1:4], n, TRUE)))
#' d$y <- rbinom(n, 1, plogis(d$x + as.integer(d$f) / 4))
#' fit <- glm_xtx(y ~ x * f, binomial, d)
#' all.equal(coef(fit), coef(glm(y ~ x * f, binomial, d)))
#' all.equal(vcov(fit), vcov(glm(y ~ x * f, binomial, d)))
#' summary(fit)
#' predict(fit, newdata = d[1:3, ], type = "response")
#' @export
glm_xtx <- function(formula, family = stats::gaussian, data, weights, na.action,
                    start = NULL, offset, control = list(),
                    contrasts = NULL, model = TRUE, y = NULL, ..., optimizer = NULL) {
    family <- xf_glm_family(family, parent.frame())
    ## (the supported families: an error otherwise)
    cf <- xf_column_family(family)
    if (!is.null(optimizer) && length(control))
        stop("With optimizer, pass control inside the optimizer list.")
    control <- do.call(stats::glm.control, as.list(control))
    cl <- match.call()
    ## argument checks (checks.R)
    design <- xf_is_design(formula)
    xf_check_call(design, c(data = !missing(data), na.action = !missing(na.action), contrasts = !is.null(contrasts)),
                  y, ...)
    if (!design && !missing(na.action)) xf_check_na(na.action, glm = TRUE)
    xf_check_fit_args(model)
    data <- if (missing(data)) NULL else data
    ## the design and the columns of a data frame, remote data or a design
    ## matrix (problem.R)
    P <- xf_problem(cl, parent.frame(), formula, data, contrasts, xf_dots(...), family = cf,
                    frame = environment(), optimize = !is.null(optimizer))
    if (!is.null(optimizer)) {
        est <- xo_fit(P, family, start, optimizer, keep_weights = model)
        if (!model || !inherits(est, "xtx_reduced") || is.null(est$linear.predictors) ||
            is.null(est$cov.unscaled)) return(est)
        return(xf_reduced_glm(est, P, cl, family, cf, control, start, names(data)))
    }
    est <- xf_glm_fit(P$x, P$cols, family, start, control, P$intercept)
    est$formula <- P$formula
    xf_fit(est, P, cl, model, "xtx_glm")
}

## A resident, unpenalized reducer fit already has the linear predictor.
## Keep its row results and the plan for new data, releasing the design.
xf_reduced_glm <- function(est, P, cl, family, cf, control, start, columns) {
    cols <- P$cols
    y <- cols$y
    cols$n <- cols$n %||% rep(1, length(y))
    cols$w <- cols$w %||% cols$n
    ck <- xf_glm_checks(cols, cf, start)
    eta <- est$linear.predictors
    mu <- cf$linkinv(eta)
    rank <- length(est$coefficients)
    res <- list(fit = list(rank = rank), eta = eta, mu = mu, dev = est$deviance,
                iter = est$iter, conv = est$converged,
                boundary = !is.null(cf$boundary) && any(cf$boundary(mu)))
    # For Bernoulli data the saturated log likelihood is zero. The null
    # deviance only needs the two counts, even without an intercept.
    if (cf$binomial && !cols$weighted && is.null(cols$off) && ck$nonint == 0) {
        m <- if (P$intercept) ck$swy / ck$n else 0.5
        null <- if (m == 0 || m == 1) 0 else sum(cf$dev(c(0, 1), m, c(ck$n - ck$swy, ck$swy)))
        fin <- list(pearson = sum((y - mu)^2 / cf$variance(mu)), zero = FALSE,
                    nulldev = null, ll = -est$value)
    } else {
        fin <- xf_glm_final(cols, cf, ck, eta, mu, est$deviance, P$intercept)
    }
    u <- list(np = rank, y = y, W = cols$w, off = cols$off, C = 0)
    report <- xf_glm_result(res, u, res, cols, family, cf, ck, control, P$intercept, fin)
    est[names(report)] <- report
    est$estimated.dispersion <- !cf$fixed_disp
    est$se <- sqrt(diag(est$cov.unscaled) * est$dispersion)
    est$y <- y
    est$n <- cols$n
    est$prior.weights <- cols$w
    est$weights <- est$weights %||% cols$w
    est$offset <- cols$off
    est$fitted.values <- mu
    est$residuals <- (y - mu) / cf$mu_eta(eta, mu)
    if (ck$nzero) est$residuals[cols$w == 0] <- 0
    est$row.names <- rownames(P$x)
    est$formula <- P$formula
    # do.call() can embed the entire input in the matched call.
    if (is.data.frame(cl$data) || inherits(cl$formula, "xtx_matrix")) cl <- NULL
    fit <- xf_fit(est, P, cl, FALSE, c("xtx_glm", class(est)))
    fit$data <- NULL
    fit$frame_call <- NULL
    fit$env <- NULL
    xf_prediction_env(fit, columns)
}

## A formula created in a wrapper can retain the whole training data
## through its environment. Keep local bindings used by transformations
## and offsets. Column values will come from newdata.
xf_prediction_env <- function(fit, columns) {
    tt <- fit$spec$terms %||% fit$terms
    if (is.null(tt)) return(fit)
    env <- environment(tt)
    top <- topenv(env)
    if (identical(env, top)) return(fit)
    vars <- attr(tt, "predvars") %||% attr(tt, "variables")
    if (is.null(columns)) columns <- vapply(Filter(is.symbol, as.list(vars)[-1L]), as.character, "")
    keys <- setdiff(c(all.names(vars), all.names(fit$offset_call)), columns)
    local <- keys[vapply(keys, function(k) !identical(get0(k, env), get0(k, top)), TRUE)]
    target <- if (length(local)) list2env(mget(local, env, inherits = TRUE), parent = top) else top
    if (!is.null(fit$terms)) environment(fit$terms) <- environment(fit$formula) <- target
    if (!is.null(fit$spec)) environment(fit$spec$terms) <- target
    if (inherits(fit$call$formula, "formula")) environment(fit$call$formula) <- target
    fit
}

## The family, as glm() resolves it.
xf_glm_family <- function(family, env) {
    if (is.character(family)) family <- get(family, mode = "function", envir = env)
    if (is.function(family)) family <- family()
    if (is.null(family$family)) {
        print(family)
        stop("'family' not recognized", call. = FALSE)
    }
    family
}

## ---- checks ------------------------------------------------------------------

## X b: a vector for a vector b (in memory, a matrix for a matrix b), a
## column remotely.
xf_mult <- function(x, b) if (is.matrix(b)) x %*% b else drop(x %*% b)

## The checks of glm() and of the family's initialize, and the sums every
## fit needs, in one pass over the rows. `cf`: the family on columns
## (xf_column_family()).
xf_glm_checks <- function(cols, cf, start) {
    chk <- list()
    ## `key`: the count of rows where the check fails (xf_c_glm_check_sums())
    add <- function(key, msg, type = "error") chk[[length(chk) + 1L]] <<- list(key = key, msg = msg, type = type)
    fam <- cf$family
    if (cf$binomial && !cols$cbind) add("out01", "y values must be 0 <= y <= 1")
    if (fam == "binomial" && !cols$cbind) add("frac", "non-integer #successes in a binomial glm!", "warning")
    if (fam == "binomial" && cols$cbind) add("frac2", "non-integer counts in a binomial glm!", "warning")
    if (fam == "poisson") add("negy", "negative values not allowed for the 'Poisson' family")
    if (fam == "quasipoisson") add("negy", "negative values not allowed for the 'quasiPoisson' family")
    if (fam == "Gamma") add("nonposy", "non-positive values not allowed for the 'Gamma' family")
    if (fam == "inverse.gaussian") add("nonposy", "positive values only are allowed for the 'inverse.gaussian' family")
    if (fam == "gaussian" && is.null(start) && cf$link %in% c("inverse", "log"))
        add(if (cf$link == "inverse") "zeroy" else "nonposy", xf_start_msg)
    s <- xf_c_glm_check_sums(cols, cf, vapply(chk, `[[`, "", "key"))
    ck <- as.list(s[c("n", "nz", "sw", "swy", "maxn", "slw", "nzero", "neg", "infw", "ly", "nonint")])
    if (ck$n == 0) stop("0 (non-NA) cases", call. = FALSE)
    if (ck$neg > 0) stop(xf_weights_msg, call. = FALSE)
    if (ck$infw > 0) stop("NA/NaN/Inf in 'weights'", call. = FALSE)
    for (j in chk) {
        v <- s[[j$key]]
        if (is.na(v) || v > 0) {
            if (j$type == "error") stop(j$msg, call. = FALSE) else warning(j$msg, call. = FALSE)
        }
    }
    ck
}

xf_start_msg <- "cannot find valid starting values: please specify some"

## ---- the fit ------------------------------------------------------------------

## The fit of a design: the fields of the estimator (see xf_fit()).
xf_glm_fit <- function(x, cols, family, start, control, intercept) {
    cf <- xf_column_family(family)
    ck <- xf_glm_checks(cols, cf, start)
    ## aliasing: the tolerance of glm.fit()'s QR
    tol <- min(1e-07, control$epsilon / 1000)
    p <- ncol(x)
    if (!is.null(start) && length(start) != p)
        stop(gettextf("length of 'start' should equal %d and correspond to initial coefs for %s",
                      p, paste(deparse(colnames(x)), collapse = ", ")), call. = FALSE)
    u <- xf_glm_units(x, cols$y, cols$w, cols$off, tol, n = cols$n, cbind = cols$cbind)
    res <- xf_irls(u, cf, control, ck$n, start)
    if (is.null(res)) stop(xf_start_msg, call. = FALSE)
    coef <- res$theta
    coef[res$fit$aliased] <- NA
    c(list(coefficients = stats::setNames(coef, colnames(x)), cov.unscaled = if (p) xf_cov_unscaled(res$fit$factor) else res$fit$cov.unscaled,
           tol = tol),
      if (!is.null(res$fit$nullspace)) list(nullspace = res$fit$nullspace),
      xf_glm_result(res, u, res, cols, family, cf, ck, control, intercept))
}

## The units of a design for the loop, its rows: the response `y`, the
## prior weights `W`, the offset `off` (NULL for none), `C`, a constant added
## to the deviance (0), and, for the starting values of a binomial family,
## the trials `n` and whether the response had two columns. The steps are
## those of xf_wls() at tolerance `tol`.
xf_glm_units <- function(x, y, W, off, tol, C = 0, n = W, cbind = FALSE) {
    p <- ncol(x)
    list(y = y, W = W, off = off %||% 0, C = C, n = n, cbind = cbind, np = p,
         lin = function(theta) xf_mult(x, theta),
         store = function(v) xf_store(x, v),
         wls = function(w2, z) {
             f <- xf_wls(x, z, w2, tol, FALSE, sums = FALSE, cov = FALSE)
             theta <- unname(f$coefficients)
             aliased <- is.na(theta)
             theta[aliased] <- 0
             list(theta = theta, rank = f$rank, aliased = aliased, factor = f$factor,
                  nullspace = f$nullspace)
         })
}

## Iteratively reweighted least squares, the loop of glm.fit(): its step
## halving, convergence rule and warnings.
##
## `u`: the units of the fit, a list with the columns `y` (response), `W`
## (prior weights) and `off` (offset, or 0), the constant `C` added to
## their deviance, `n` and `cbind` (the trials of a binomial response and
## whether it had two columns, for the starting values), `np` (the number
## of parameters), and the two operations that differ between models:
## lin(theta), the linear predictor at parameters theta, without the
## offset, and wls(w2, z), the weighted least squares fit of the working
## responses z with working weights w2: list(theta (the parameters, zero
## where aliased), rank, aliased, ...). Remotely, store() names intermediate
## expressions in SQL projections.
## `cf`: the family on columns. `nobs`: the number of rows. `start`:
## starting parameters, or NULL; `eta`: a starting linear predictor, or
## NULL (then that of `start`, or of the family's starting means).
##
## The loop holds few columns at a time (those of one state, and the
## working columns only during the step): garbage collection is a third of
## the time of a fit in memory, and what stays reachable makes it slower.
##
## Returns NULL when the starting values are not valid, else a list:
## `theta` (the parameters), `fit` (the last weighted least squares fit),
## `iter`, `conv`, `boundary`, and `eta`, `mu` and `dev` at theta.
xf_irls <- function(u, cf, control, nobs, start = NULL, eta = NULL) {
    offset <- function(eta) if (identical(u$off, 0)) eta else eta + u$off
    ## the fitted means and the deviance at a linear predictor; `valid`: no
    ## value that the family or the link refuse; `ok`: also a finite
    ## deviance; `extreme`: means numerically at the boundary (the sums count
    ## rows: valid() and boundary() are never NA)
    store <- u$store %||% identity
    at <- function(eta) {
        eta <- store(eta)
        mu <- store(cf$linkinv(eta))
        s <- xf_c_glm_state(u$y, mu, u$W, eta, cf)
        dev <- s[1L] + u$C
        list(eta = eta, mu = mu, dev = dev, valid = isTRUE(s[2L] == 0), ok = is.finite(dev) && isTRUE(s[2L] == 0),
             extreme = isTRUE(s[3L] > 0))
    }
    move <- function(theta) at(offset(u$lin(theta)))
    ## (parameters that are not a numeric vector, as those of a fit with FE
    ## whose values stay in the database, come with their own operations)
    finite <- u$finite %||% function(theta) all(is.finite(theta))
    mix <- u$mix %||% function(a, b) (a + b) / 2
    if (u$np == 0L) {
        cur <- at(0 * u$y + u$off)
        if (!cur$valid) return(NULL)
        return(c(cur, list(theta = numeric(0), iter = 0L, conv = TRUE, boundary = TRUE,
                           fit = list(rank = 0L, aliased = logical(0), cov.unscaled = matrix(0, 0, 0)))))
    }
    if (is.null(eta))
        eta <- if (is.null(start)) cf$linkfun(cf$mustart(u$y, u$W, u$n, u$cbind)) else offset(u$lin(start))
    cur <- at(eta)
    eta <- NULL
    if (!cur$valid) return(NULL)
    theta <- start
    fit <- NULL
    conv <- boundary <- FALSE
    for (iter in seq_len(control$maxit)) {
        wk <- xf_irls_working(u, cur, cf)
        if (is.null(wk)) {
            warning(gettextf("no observations informative at iteration %d", iter), call. = FALSE)
            break
        }
        f <- if (wk$finite) u$wls(wk$w2, wk$z)
        wk <- NULL
        if (is.null(f) || !finite(f$theta)) {
            warning(gettextf("non-finite coefficients at iteration %d", iter), call. = FALSE)
            break
        }
        if (nobs < f$rank)
            stop(sprintf(ngettext(nobs, "X matrix has rank %d, but only %d observation",
                                  "X matrix has rank %d, but only %d observations"), f$rank, nobs), call. = FALSE)
        ## (the fit of the last iteration is released before the next state
        ## is computed)
        fit <- f
        f <- NULL
        new <- fit$theta
        nxt <- move(new)
        if (control$trace) cat("Deviance = ", nxt$dev, " Iterations - ", iter, "\n", sep = "")
        ## step halving, towards the parameters of the last iteration
        boundary <- !nxt$ok
        if (boundary) {
            if (is.null(theta))
                stop("no valid set of coefficients has been found: please supply starting values", call. = FALSE)
            warning(if (is.finite(nxt$dev)) "step size truncated: out of bounds"
                    else "step size truncated due to divergence", call. = FALSE)
            for (ii in seq_len(control$maxit)) {
                new <- mix(new, theta)
                nxt <- move(new)
                if (nxt$ok) break
            }
            if (!nxt$ok) stop("cannot correct step size", call. = FALSE)
            if (control$trace) cat("Step halved: new deviance = ", nxt$dev, "\n", sep = "")
        }
        conv <- abs(nxt$dev - cur$dev) / (0.1 + abs(nxt$dev)) < control$epsilon
        theta <- new
        cur <- nxt
        if (conv) break
    }
    if (is.null(fit)) stop("The fit failed: no valid coefficients were found.", call. = FALSE)
    if (!conv) warning("glm.fit: algorithm did not converge", call. = FALSE)
    if (boundary) warning("glm.fit: algorithm stopped at boundary value", call. = FALSE)
    if (cur$extreme)
        warning(if (cf$family == "binomial") "glm.fit: fitted probabilities numerically 0 or 1 occurred"
                else "glm.fit: fitted rates numerically 0 occurred", call. = FALSE)
    c(cur, list(theta = theta, fit = fit, iter = iter, conv = conv, boundary = boundary))
}

## The working weights and responses of the units `u` at a state `s` of the
## loop (eta, mu), with glm.fit()'s checks: list(w2, z, finite); NULL when
## no observation is informative. (kernels.R: in memory one pass in C.)
xf_irls_working <- function(u, s, cf) {
    r <- xf_c_irls_working(u$W, s$eta, s$mu, u$y, u$off, cf$variance(s$mu), cf$mu_eta(s$eta, s$mu))
    n <- r[[3L]]
    if (isTRUE(is.na(n[1L]) || n[1L] > 0)) stop("NAs in V(mu)", call. = FALSE)
    if (isTRUE(n[2L] > 0)) stop("0s in V(mu)", call. = FALSE)
    if (isTRUE(is.na(n[3L]) || n[3L] > 0)) stop("NAs in d(mu)/d(eta)", call. = FALSE)
    if (!isTRUE(n[4L] > 0)) return(NULL)
    w2 <- r[[1L]]
    z <- r[[2L]]
    ## Name both working columns in the same remote projection.
    if (!is.null(u$store) && xf_is_column(w2) && xf_is_column(z)) {
        wz <- u$store(cbind(w2, z))
        w2 <- wz[, 1L]
        z <- wz[, 2L]
    }
    list(w2 = w2, z = z, finite = isTRUE(n[5L] == 0))
}

## The fields of a fit that every GLM shares, from the result `res` of the
## loop on units `u`: the deviances, AIC and degrees of freedom, and the
## sums of the dispersion. `rows`: the linear predictor `eta` and the fitted
## means `mu` of the rows.
xf_glm_result <- function(res, u, rows, cols, family, cf, ck, control, intercept,
                          fin = xf_glm_final(cols, cf, ck, rows$eta, rows$mu, res$dev, intercept)) {
    rank <- res$fit$rank
    if (!is.null(cols$off) && intercept && u$np > 0L) fin$nulldev <- xf_glm_null(u, cf, control, ck$n, res$mu)
    nobs <- ck$nz
    if (nobs < .Machine$integer.max) nobs <- as.integer(nobs)
    list(rank = rank, deviance = res$dev, null.deviance = fin$nulldev,
         aic = xf_glm_aic(cf, ck, res$dev, fin$ll) + 2 * rank, iter = res$iter, converged = res$conv,
         boundary = res$boundary, df.residual = nobs - rank, df.null = nobs - as.integer(intercept),
         nobs = nobs, rows = ck$n, pearson = fin$pearson, zero_weights = fin$zero, family = family,
         intercept = intercept, control = control)
}

## The sums over the rows of a fit, at its linear predictor eta and fitted
## means mu: the Pearson statistic of the dispersion (over the rows with a
## weight, where d mu / d eta is not zero; `zero`: whether some rows are left
## out), the null deviance (without the refit) and the sum of weighted log
## densities of the AIC.
xf_glm_final <- function(cols, cf, ck, eta, mu, dev, intercept) {
    y <- cols$y
    w <- cols$w
    good <- (w > 0) & (cf$mu_eta(eta, mu) != 0)
    wtd <- if (intercept) ck$swy / ck$sw else cf$linkinv(0 * y + (cols$off %||% 0))
    ## (the weighted log densities of binomial, poisson and Gamma; zero for
    ## the others)
    ll <- cf$loglik(y, mu, w, m = if (cf$aic == "binomial" && ck$maxn > 0) cols$n else w, disp = dev / ck$sw)
    s <- xf_sums(xf_ifelse(good, w * (y - mu)^2 / cf$variance(mu), 0), xf_count(good, negate = TRUE),
                 cf$dev(y, wtd, w), ll)
    list(pearson = s[1L], zero = isTRUE(s[2L] > 0), nulldev = s[3L], ll = s[4L])
}

## The AIC of glm.fit() (without 2 * rank) from sums over rows: `ll` is the
## sum of weighted log densities for binomial, poisson and Gamma.
xf_glm_aic <- function(cf, ck, dev, ll) {
    switch(cf$aic,
           gaussian = {
               nobs <- ck$n
               if (ck$nzero > 0) Inf else nobs * (log(dev / nobs * 2 * pi) + 1) + 2 - ck$slw
           },
           binomial = -2 * ll,
           poisson = if (ck$nonint > 0) Inf else -2 * ll,
           Gamma = -2 * ll + 2,
           inverse.gaussian = ck$sw * (1 + log(dev / ck$sw * 2 * pi)) + 3 * ck$ly + 2,
           NA_real_)
}

## The null deviance of a fit with an offset and an intercept, refitted as
## glm() does: the intercept alone on the rows of the fit (units `u`),
## starting from its fitted means `mu`.
xf_glm_null <- function(u, cf, control, nobs, mu) {
    u$np <- 1L
    ## (one number: not the parameters of the units, which can have their own
    ## operations)
    u$finite <- u$mix <- NULL
    u$lin <- function(theta) theta
    u$wls <- function(w2, z) {
        s <- xf_sums(w2, w2 * z)
        if (!all(is.finite(s))) return(NULL)
        list(theta = if (s[1L] > 0) s[2L] / s[1L] else 0, rank = as.integer(s[1L] > 0))
    }
    res <- xf_irls(u, cf, control, nobs, eta = cf$linkfun(mu))
    if (is.null(res)) stop(xf_start_msg, call. = FALSE)
    if (!res$conv)
        warning("fitting to calculate the null deviance did not converge -- increase 'maxit'?", call. = FALSE)
    res$dev
}
