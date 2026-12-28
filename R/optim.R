xo_names <- function(x, choices, label) {
    if (!is.list(x) || (length(x) && (is.null(names(x)) || anyDuplicated(names(x)) ||
                                     !all(names(x) %in% choices))))
        stop("Invalid ", label, ". Allowed names are ", paste(choices, collapse = ", "), ".")
}

xo_vector <- function(x, n, label) {
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)))
        stop(label, " must be a finite numeric vector of length ", n, ".")
}

xo_control <- function(control, p) {
    defaults <- list(tol = 1e-7, maxit = 1000L, cg_maxit = min(1000L, 2 * p),
                     cg_tol = 1e-8, adaptive = TRUE, cells = TRUE, preconditioner = "auto",
                     delta = 1, tau = 0.5)
    xo_names(control, names(defaults), "control")
    defaults[names(control)] <- control
    for (k in c("maxit", "cg_maxit")) checkmate::assert_int(defaults[[k]], lower = 1)
    for (k in c("tol", "cg_tol", "delta", "tau")) {
        checkmate::assert_number(defaults[[k]], finite = TRUE)
        if (defaults[[k]] <= 0) stop(k, " must be positive.")
    }
    checkmate::assert_flag(defaults$adaptive)
    checkmate::assert_flag(defaults$cells)
    checkmate::assert_choice(defaults$preconditioner, c("auto", "diagonal"))
    if (defaults$cg_tol >= 1) stop("cg_tol must be less than one.")
    if (defaults$tau >= 1) stop("tau must be less than one.")
    defaults
}

## Build a small operator interface. Trial points can reuse the current
## predictor plus a scalar multiple of a single design product.
xo_problem <- function(X, y, w, offset, obj, pen, ctl, method) {
    n <- length(y)
    mult <- function(b) drop(X %*% b)
    trans <- function(r) drop(crossprod(X, r))
    eta <- function(b) {
        if (!any(b != 0)) return(offset %||% numeric(n))
        if (is.null(offset)) mult(b) else mult(b) + offset
    }
    native <- !is.null(obj$kind)
    kernel <- if (native) xo_kernel(obj$kind, y, w, ctl$delta)
    if (!native && is.null(w)) w <- rep(1, n)
    ## Direct Newton and first-order solvers only need coefficient-sized
    ## summaries. Matrix-free solvers use the curvature in gram_operator().
    products <- NULL
    if (native && method %in% c("newton", "lbfgs", "fista")) {
        plan <- XtX::design_prepare(X, cells = ctl$cells)
        products <- function(beta, hessian = FALSE) {
            if (any(!is.finite(beta))) return(NULL)
            keys <- c("value", "gradient", if (hessian) "hessian")
            z <- tryCatch(XtX::design_products(plan, beta, kernel, offset = offset, outputs = keys),
                          xtx_invalid_trial = function(e) NULL)
            if (is.null(z)) return(NULL)
            z$value <- z$value + sum(pen$ridge * beta^2) / 2
            z$gradient <- z$gradient + pen$ridge * beta
            if (is.finite(z$value) && all(is.finite(z$gradient)) && all(is.finite(z$hessian))) z
        }
    }
    ## The accepted line-search point is ordinarily the next iterate.
    ## Cache only this last state, never a history of n-vectors.
    last <- state <- NULL
    at <- function(e) {
        if (!identical(e, last)) {
            state <<- kernel(e)
            last <<- e
        }
        state
    }
    evaluate <- function(fun, e, label) {
        z <- fun(y, e)
        if (!is.numeric(z) || length(z) != n || !is.null(dim(z)))
            stop(label, " must return one numeric value per observation.")
        z <- w * z
        z[w == 0] <- 0
        z
    }
    loss <- function(b, e) {
        if (any(!is.finite(e))) return(Inf)
        value <- if (native) at(e)[[1L]] else sum(evaluate(obj$loss, e, "loss"))
        value + sum(pen$ridge * b^2) / 2
    }
    score <- function(e) {
        r <- if (native) at(e)[[2L]] else evaluate(obj$gradient, e, "gradient")
        if (any(!is.finite(r))) stop("Non-finite gradient.")
        r
    }
    grad <- function(b, e) trans(score(e)) + pen$ridge * b
    curvature <- function(e) {
        h <- if (native) at(e)[[3L]] else evaluate(obj$hessian, e, "hessian")
        if (any(!is.finite(h) | h < 0)) stop("Curvature must be finite and nonnegative.")
        h
    }
    list(X = X, y = y, w = w, pen = pen, ctl = ctl, native = native, mult = mult,
         trans = trans, eta = eta, loss = loss, score = score, grad = grad, curvature = curvature,
         products = products)
}

## Build the first set of products inside the solver so its initial
## Hessian can be released as soon as a new step replaces it.
xo_initial <- function(P, b, hessian = FALSE) {
    if (is.null(P$products)) return(NULL)
    state <- P$products(b, hessian = hessian)
    if (is.null(state) || !is.finite(state$value + P$pen$value(b)))
        stop("Invalid initial point. Supply a feasible start.")
    state
}

#' Optimize an observation-wise loss on a structured design
#'
#' Minimize the weighted **sum** of losses plus a penalty. The linear
#' predictor is `eta = X %*% beta + offset`. No dense design is required.
#' Direct Newton and the reducer form a full Gram matrix.
#'
#' @param X An [XtX::design_matrix()], numeric matrix or replayable reader design.
#' @param y Numeric response. For streams supply the column name for each
#'   row input. Remote designs also accept remote columns. In memory,
#'   binomial objectives also accept factors
#'   (first level is failure) and matrices of successes and failures.
#' @param objective One of `"least_squares"` (half squared error),
#'   `"logistic"` or `"poisson"` (negative log likelihood up to constants),
#'   `"huber"` or `"quantile"` (pinball loss). A standard R family or
#'   family function uses the corresponding canonical loss when available,
#'   otherwise half deviance and Fisher scoring curvature. For a custom
#'   objective supply a list of functions `loss(y, eta)`, `gradient(y, eta)`
#'   and optionally `hessian(y, eta)`. Each returns one unweighted number
#'   per row. Derivatives are with respect to eta. Curvature must be
#'   nonnegative. Return infinite loss for invalid trial points.
#'   For the reducer, add `constant_hessian = TRUE` to the list only
#'   when the Hessian is independent of the predictor. This reuses
#'   the initial factorization across all steps.
#' @param method With remote designs and streams, `"auto"` selects `"reduce"`.
#'   In memory automatic selection uses `"pdhg"` for quantiles, `"fista"`
#'   for nonsmooth penalties and `"lbfgs"` for Huber or missing curvature.
#'   Otherwise it chooses among `"newton"`, `"pcg"` and `"newton_cg"`
#'   as described below.
#' @param weights Optional nonnegative observation weights.
#' @param offset Optional vector added to the linear predictor.
#' @param start Optional feasible initial coefficients in column order.
#'   By default start at zero, adjusting the intercept when necessary
#'   for family domains. Supply a start if this point is invalid.
#' @param penalty A named list. `lambda` (default 0) multiplies the sum of
#'   `alpha` times the L1 norm and `(1 - alpha)/2` times the squared L2
#'   norm. Set `alpha` to 0 (default) for ridge, 1 for lasso or an intermediate
#'   value for elastic net. `factor` gives nonnegative multipliers per column,
#'   defaulting to 1 except 0 for a column named `(Intercept)`. Optional
#'   `groups` labels replace the L1 norm by the sum of within-group L2
#'   norms (equal multipliers within each group). `nonnegative = TRUE`
#'   constrains all coefficients, including the intercept.
#' @param control Named list with `tol` (absolute optimality tolerance,
#'   default 1e-7), `maxit` (1000 outer iterations, 20000 for quantiles),
#'   `cg_tol` (relative inner residual tolerance, 1e-8), `cg_maxit` (twice
#'   the column count capped at 1000), `adaptive` (adjust the inner
#'   tolerance, default TRUE), `preconditioner` (`"auto"` to
#'   exploit disjoint indicator groups where available, `"diagonal"` for
#'   Jacobi),
#'   `cells` (reuse group and pair summaries for PCG and
#'   Newton-CG, default TRUE), `delta` (Huber threshold, 1), `tau`
#'   (quantile in the open unit interval, 0.5).
#' @details
#' The `"reduce"` method applies [XtX::design_reduce()] once per pass,
#' using the whole design in memory or batches for replayable sources.
#' Built-in objectives use native [XtX::design_products()] tiles on supported
#' numeric designs and index-coded factors. Other layouts and custom R
#' objectives use whole-batch products. Set `options(xtx.threads = n)` to
#' control native parallelism.
#' Remote batch reads use nanoarrow with duckdb 1.5.6 or newer when
#' supported by XtX. Otherwise install arrow. Use numeric responses for remote or
#' reader inputs and keep the data unchanged throughout fitting.
#' The supported likelihoods are Gaussian identity, binomial logit and
#' Poisson log. Smooth custom objectives with nonnegative curvature,
#' Huber loss and ridge penalties also work. The information matrix
#' must be positive definite and fit in memory. Use the default GLM
#' path for aliased designs.
#'
#' The reducer uses Cholesky Newton steps with step halving. Both the
#' Fisher decrement relative to `0.1 + abs(deviance)` and the absolute
#' relative change in deviance must be below `control$tol` on a full
#' step. For other losses use twice the penalized loss as deviance.
#' Other controls are `maxit` and `delta`. For unpenalized likelihood
#' fits [stats::vcov()] uses the information before the last step
#' (`control$information = "previous"`). Choose `"estimate"` to use the
#' information at the reported coefficients with the same stopping rule.
#'
#' Gaussian identity on streams and remote designs uses weighted
#' [XtX::design_products()] moments and normally makes one source pass.
#' For unscaled SQL designs with a database response and no weights or
#' offset, the database computes the moments directly. Other designs
#' use batches. A second pass with blocked QR protects nearly exact fits and poorly
#' conditioned systems. Compression does not change this algorithm.
#'
#' The initial pass also validates the data. For other streamed and remote fits
#' the reducer tries compression in [XtX::design_reduce()] during that pass unless
#' `options(xtx.remote_compress = FALSE)`. In memory it defaults to off.
#' Set `control$compress` to TRUE or FALSE to override.
#' Identical design inputs and offsets share weighted statistics for
#' Gaussian, binomial and Poisson fits. All-distinct inputs, exceeded
#' bounds and unsupported objectives keep the usual reduction.
#'
#' `passes` counts passes over the original data. `evaluations`
#' also includes trials on compressed patterns and retries from `halvings`.
#' Check `compressed` and either `patterns` or `compression_reason`.
#' In-memory fits return the original rows' predictors even after grouping.
#' Batched fits omit `linear.predictors` to avoid observation-length output.
#'
#' For smooth objectives with curvature, automatic selection tries
#' direct Cholesky on ordinary numeric matrices with at least as many
#' rows as columns, when its estimated work fits within the work of the
#' allowed CG iterations. Structured designs, underdetermined systems and
#' failed direct solves use PCG for least squares or Newton-CG otherwise.
#'
#' PCG uses a diagonal preconditioner with block corrections for factors and
#' varying slopes through [XtX::gram_operator()]. Treatment-coded
#' factors can share a numeric basis including multiple predictors,
#' polynomials or splines. With `cells = TRUE`, the operator also groups
#' rows across factors. Complete factorials with nonsingular local blocks
#' and no penalty can use an exact preconditioner. Shared coefficients
#' are solved through a Schur complement.
#' Adaptive PCG can tighten the relative tolerance
#' for least squares to avoid restarting. Newton-CG starts with looser
#' solves and tightens them as the gradient shrinks. Set `adaptive = FALSE`
#' for fixed `cg_tol`. The explicit
#' `"newton"` method requires an invertible Hessian. Both Newton methods require curvature.
#' L-BFGS keeps ten correction pairs. All use backtracking.
#'
#' FISTA uses accelerated proximal gradient with restarts. Primal-dual
#' hybrid gradient (PDHG) handles the exact nonsmooth quantile loss.
#' Check convergence, particularly for poorly scaled or separable data.
#' These solvers do not detect aliasing or certify existence or uniqueness.
#' @return An `xtx_optim` list with `coefficients` (also available via
#'   [stats::coef()]), `linear.predictors`, penalized objective `value`,
#'   `method`, outer iteration count `iter`, `converged`, `message` and
#'   `error` (maximum absolute gradient or unit-step proximal fixed-point
#'   residual, including the dual residual for PDHG). Newton and PCG also
#'   return `cg_iter`, the total number of inner CG iterations.
#' @examples
#' X <- XtX::design_matrix(~ wt + factor(cyl), mtcars)
#' fit <- optimize_xtx(X, mtcars$mpg)
#' coef(fit)
#' src <- XtX::design_matrix(~ wt, function(i) mtcars[(16*i-15):(16*i), ], n_chunks = 2, prototype = mtcars)
#' coef(optimize_xtx(src, "mpg", method = "reduce"))
#' optimize_xtx(X, mtcars$am, binomial(), penalty = list(lambda = 1))$converged
#' squared <- list(loss = function(y, eta) (eta - y)^2 / 2,
#'                 gradient = function(y, eta) eta - y)
#' coef(optimize_xtx(X, mtcars$mpg, squared))
#' @export
optimize_xtx <- function(X, y, objective = "least_squares", method = "auto",
                         weights = NULL, offset = NULL, start = NULL,
                         penalty = NULL, control = list()) {
    if (identical(method, "reduce") || (identical(method, "auto") && inherits(X, c("xtx_stream", "xtx_remote"))))
        return(xo_reduce(X, y, objective, weights, offset, start, penalty, control))
    if (inherits(X, "xtx_remote") || !(inherits(X, "xtx_matrix") || (is.matrix(X) && is.numeric(X))))
        stop("X must be an in-memory XtX design or a numeric matrix.")
    n <- nrow(X)
    p <- ncol(X)
    if (!n || !p || !XtX::design_finite(X)) stop("X must be finite and nonempty.")
    ctl <- xo_control(control, p)
    pen <- xo_penalty(penalty, X)
    w <- weights
    b <- start %||% numeric(p)
    if (!is.null(w)) {
        xo_vector(w, n, "weights")
        if (any(w < 0) || !any(w > 0)) stop("Use nonnegative weights with a positive sum.")
    }
    if (!is.null(offset)) xo_vector(offset, n, "offset")
    xo_vector(b, p, "start")
    if (is.function(objective)) objective <- objective()
    family <- inherits(objective, "family")
    if ((family && objective$family %in% c("binomial", "quasibinomial")) ||
        identical(objective, "logistic")) {
        if (is.factor(y)) y <- as.numeric(y != levels(y)[1L])
        if (is.matrix(y)) {
            if (!is.numeric(y) || nrow(y) != n || ncol(y) != 2L || any(!is.finite(y) | y < 0))
                stop("Use two columns of nonnegative binomial counts.")
            trials <- rowSums(y)
            w <- if (is.null(w)) trials else w * trials
            y <- ifelse(trials == 0, 0, y[, 1L] / trials)
            if (!any(w > 0)) stop("No positive-weight trials.")
        }
    }
    if (is.logical(y)) y <- as.numeric(y)
    xo_vector(y, n, "y")
    if (family) {
        if (objective$family %in% c("binomial", "quasibinomial") && any(y < 0 | y > 1))
            stop("Binomial responses must be in [0, 1].")
        if (objective$family %in% c("poisson", "quasipoisson") && any(y < 0))
            stop("Poisson responses must be nonnegative.")
        if (objective$family %in% c("Gamma", "inverse.gaussian") && any(y <= 0))
            stop("This family requires positive responses.")
        if (is.null(start) && any(colnames(X) == "(Intercept)")) {
            e0 <- offset %||% 0
            if (!objective$valideta(e0) || !objective$validmu(objective$linkinv(e0))) {
                avg <- function(v) if (is.null(w)) mean(v) else weighted.mean(v, w)
                b[colnames(X) == "(Intercept)"] <- objective$linkfun(avg(y)) -
                    (if (is.null(offset)) 0 else avg(offset))
            }
        }
    }
    obj <- xo_objective(objective, y, ctl$delta, ctl$tau)
    quant <- identical(objective, "quantile")
    if (quant && is.null(control$maxit)) ctl$maxit <- 20000L
    quadratic <- identical(objective, "least_squares") ||
        (family && objective$family == "gaussian" && objective$link == "identity")
    has_curvature <- !is.null(obj$kind) || is.function(obj$hessian)
    if (!quant && is.null(obj$kind) && !is.function(obj$gradient)) stop("Supply a gradient function.")
    checkmate::assert_choice(method, c("auto", "pcg", "newton", "newton_cg", "lbfgs",
                                       "fista", "pdhg"))
    auto <- method == "auto"
    if (auto) {
        method <- if (quant) "pdhg" else if (pen$nonsmooth) "fista" else
            if (!has_curvature || identical(objective, "huber")) "lbfgs" else
            if (xo_use_direct(X, ctl)) "newton" else if (quadratic) "pcg" else "newton_cg"
    }
    if (quant != (method == "pdhg")) stop("Use pdhg only for the quantile objective.")
    if (pen$nonsmooth && !method %in% c("fista", "pdhg"))
        stop("Use fista for nonsmooth penalties on smooth objectives.")
    if (method == "pcg" && !quadratic) stop("PCG requires least squares.")
    if (method %in% c("newton", "newton_cg") && !has_curvature)
        stop("This method requires a hessian function.")
    P <- xo_problem(X, y, w, offset, obj, pen, ctl, method)
    if (is.null(P$products) && !is.finite(P$loss(b, P$eta(b)) + pen$value(b)))
        stop("Invalid initial point. Supply a feasible start.")
    result <- switch(method,
        lbfgs = xo_lbfgs(P, b),
        fista = xo_fista(P, b),
        pdhg = xo_pdhg(P, b),
        xo_newton(P, b, method, auto, quadratic)
    )
    b <- result$coefficients
    names(b) <- colnames(X)
    result$coefficients <- b
    result$method <- result$method %||% method
    result$linear.predictors <- P$eta(b)
    if (is.null(result$value)) result$value <- P$loss(b, result$linear.predictors) + pen$value(b)
    class(result) <- "xtx_optim"
    result
}

xo_result <- function(b, iter, error, tol, reason = "iteration limit") {
    ok <- is.finite(error) && error <= tol
    list(coefficients = b, iter = iter, converged = ok, error = error,
         message = if (ok) "converged" else reason)
}

## Reuse formula processing, including offsets and binomial trial counts.
xo_fit <- function(P, objective, start, optimizer, keep_weights = FALSE) {
    if (is.character(optimizer)) optimizer <- list(method = optimizer)
    xo_names(optimizer, c("method", "penalty", "control"), "optimizer")
    if (keep_weights && identical(optimizer$method, "reduce"))
        return(xo_reduce(P$x, P$cols$y, objective, P$cols$w, P$cols$off, start,
                         optimizer$penalty, optimizer$control %||% list(), keep_weights = TRUE))
    optimize_xtx(P$x, P$cols$y, objective, method = optimizer$method %||% "auto",
                 weights = P$cols$w, offset = P$cols$off, start = start,
                 penalty = optimizer$penalty, control = optimizer$control %||% list())
}
