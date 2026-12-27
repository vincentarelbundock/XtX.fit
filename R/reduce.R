## All calls to the reader use the same coefficients within a pass. Only
## summaries and, optionally, a bounded pattern table cross batches.
xo_reduce <- function(X, y, objective, weights, offset, start, penalty, control, keep_weights = FALSE) {
    xo_names(control, c("tol", "maxit", "delta", "information", "compress"), "control")
    information <- control$information %||% "previous"
    checkmate::assert_choice(information, c("previous", "estimate"))
    control$information <- NULL
    batched <- inherits(X, c("xtx_stream", "xtx_remote"))
    compress <- control$compress %||% (batched && !isFALSE(getOption("xtx.remote_compress")))
    checkmate::assert_flag(compress)
    control$compress <- NULL
    p <- ncol(X)
    if (!length(p) || !p) stop("Supply a design with at least one column.")
    ctl <- xo_control(control, p)
    pen <- xo_penalty(penalty, X)
    if (pen$nonsmooth) stop("The reducer supports only smooth ridge penalties.")
    if (is.function(objective)) objective <- objective()
    obj <- xo_objective(objective, numeric(), ctl$delta, ctl$tau)
    kind <- obj$kind
    if (is.null(kind) && (!is.function(obj$gradient) || !is.function(obj$hessian)))
        stop("The reducer needs a gradient and a hessian.")
    if (inherits(objective, "family") && (is.null(kind) || startsWith(objective$family, "quasi")))
        stop("Use a Gaussian identity, binomial logit or Poisson log family with the reducer.")
    beta <- start %||% numeric(p)
    xo_vector(beta, p, "start")
    passes <- evaluations <- 0L
    patterns <- NULL
    compression_reason <- if (isFALSE(compress)) "disabled" else
        if (is.null(kind) || kind > 3L) "unsupported objective"
    gaussian <- identical(kind, 1L)
    ## Normalize once for a resident design. For a stream normalize each
    ## batch, including the case of an empty binomial trial.
    prepare <- function(y, w, off, n) {
        # Only compression, custom callbacks and trial counts need explicit
        # unit weights. Native row kernels accept NULL for unweighted data.
        if (is.null(w) && (compress || is.null(kind) || is.matrix(y))) w <- rep(1, n)
        ## Native kernels validate the normalized values. Guard dimensions
        ## before conversion and check trial weights before multiplying.
        if (!is.null(w)) {
            if (is.null(kind) || (gaussian && batched) || (identical(kind, 2L) && is.matrix(y))) {
                xo_vector(w, n, "weights")
                if (any(w < 0)) stop("Use nonnegative weights.")
            } else if (!is.numeric(w) || length(w) != n || !is.null(dim(w))) {
                stop("Supply one numeric weight per row.")
            }
            w <- as.double(w)
        }
        if (!is.null(off)) xo_vector(off, n, "offset")
        if (identical(kind, 2L)) {
            if (is.factor(y)) {
                if (batched) stop("Encode a streamed factor response as numeric before fitting.")
                y <- y != levels(y)[1L]
            }
            if (is.matrix(y)) {
                if (!is.numeric(y) || ncol(y) != 2L || nrow(y) != n || any(!is.finite(y) | y < 0))
                    stop("Use two columns of nonnegative binomial counts.")
                trials <- rowSums(y)
                w <- w * trials
                y <- ifelse(trials == 0, 0, y[, 1L] / trials)
            }
        }
        if (is.logical(y)) y <- as.numeric(y)
        if (is.null(kind) || (gaussian && batched)) xo_vector(y, n, "y")
        else if (!is.numeric(y) || length(y) != n || !is.null(dim(y)))
            stop("Supply one numeric response per row.")
        list(y = as.double(y), w = w, off = off)
    }
    if (!batched) {
        a <- prepare(y, weights, offset, nrow(X))
        y <- a$y
        weights <- a$w
        offset <- a$off
    }
    ## A resident or compressed input keeps its bound kernel and plan.
    ## A streamed batch lives only for the current call.
    kernel <- if (!batched && !is.null(kind)) xo_kernel(kind, y, weights, ctl$delta)
    plan <- NULL
    ## Capture normalized trials and prior weights in the same callback
    ## as the initial fit. Never re-read a source to decide on compression.
    reduce <- function(fun, initial) {
        evaluations <<- evaluations + 1L
        if (!is.null(patterns)) {
            z <- fun(patterns$x, patterns$y, patterns$w, patterns$off)
            z$value <- z$value + patterns$within
            z$n <- totals[["n"]]
            return(z)
        }
        passes <<- passes + 1L
        attempt <- initial && is.null(compression_reason)
        normalized <- NULL
        batch <- function(D, y, w, off) {
            a <- if (batched) prepare(y, w, off, nrow(D)) else list(y = y, w = w, off = off)
            if (attempt) normalized <<- a
            fun(D, a$y, a$w, a$off)
        }
        if (!attempt) return(XtX::design_reduce(X, batch, y = y, w = weights, off = offset))
        stats <- function(y, w, off) {
            a <- normalized
            if (gaussian) list(w = a$w, y = a$y) else list(w = a$w, wy = a$w * a$y)
        }
        grouped <- XtX::design_reduce(X, y = y, w = weights, off = offset,
            FUN = batch, compress = list(statistics = stats,
                by = if (is.null(offset)) character() else "off",
                moments = if (gaussian) c("y", "w")))
        compression_reason <<- grouped$reason
        if (grouped$compressed) {
            w <- grouped$sums$w
            within <- 0
            if (gaussian) {
                mean <- grouped$moments$mean
                within <- sum(grouped$moments$ss) / 2
            } else {
                mean <- numeric(length(w))
                keep <- w > 0
                mean[keep] <- grouped$sums$wy[keep] / w[keep]
            }
            patterns <<- list(x = grouped$x, y = mean, w = w, off = grouped$keys$off, within = within)
            kernel <<- xo_kernel(kind, mean, w, ctl$delta)
            plan <<- XtX::design_prepare(grouped$x)
        }
        grouped$result
    }
    ## The plan already checks the design. Preserve the reducer's error
    ## on non-finite rows without a second scan of valid inputs.
    prepared <- function(D) tryCatch(XtX::design_prepare(D), error = function(e) {
        if (!XtX::design_finite(D)) stop("Design contains non-finite values.")
        stop(e)
    })
    ## Difference between negative log likelihood and half deviance.
    summarize <- function(D, y, w) {
        if (is.null(kind) && !XtX::design_finite(D)) stop("Design contains non-finite values.")
        constant <- 0
        if (identical(kind, 2L)) {
            j <- y > 0 & y < 1
            z <- y[j]
            constant <- sum((if (is.null(w)) 1 else w[j]) * (z * log(z) + (1 - z) * log1p(-z)))
        } else if (identical(kind, 3L)) {
            j <- y > 0
            constant <- sum((if (is.null(w)) 1 else w[j]) * y[j] * (log(y[j]) - 1))
        }
        c(n = length(y), positive = if (is.null(w)) length(y) else sum(w > 0), constant = constant)
    }
    fixed <- identical(kind, 1L) || (is.null(kind) && isTRUE(objective$constant_hessian))
    if (is.null(kind) && !is.null(objective$constant_hessian))
        checkmate::assert_flag(objective$constant_hessian)
    ridge <- any(pen$ridge != 0)
    gram <- function(D, h) {
        if (all(h == h[1L])) {
            H <- crossprod(D)
            if (all(is.finite(H))) return(if (h[1L] == 1) H else h[1L] * H)
        }
        if (is.matrix(D)) crossprod(D, h * D) else crossprod(D, weights = h)
    }
    factorize <- function(s) {
        H <- s$hessian
        if (is.null(H)) {
            ## A small decrement can still be followed by a large change
            ## in deviance. Recover deferred curvature without another read.
            h <- s$h
            if (is.null(h)) h <- kernel(s$eta)$hessian
            H <- gram(X, h)
        }
        if (ridge) diag(H) <- diag(H) + pen$ridge
        tryCatch(chol(H), error = function(e)
            stop("Singular information matrix. Check the design or use a ridge penalty."))
    }
    evaluate <- function(b, initial = FALSE, last = FALSE, predictor = NULL) {
        need_info <- initial || (!fixed && (batched || !is.null(patterns) || !last || information == "estimate"))
        zero <- !any(b != 0)
        ## A nonfinite trial is recoverable by step halving. Reader and
        ## callback errors, including invalid dimensions, must propagate.
        invalid <- function() stop(errorCondition("Invalid trial point", class = "xo_invalid"))
        batch <- function(D, y, w, off) {
            if (!is.null(kind)) {
                if (any(!is.finite(b))) invalid()
                if (is.null(kernel)) {
                    K <- xo_kernel(kind, y, w, ctl$delta)
                    design <- prepared(D)
                } else {
                    if (is.null(plan)) plan <<- prepared(D)
                    K <- kernel
                    design <- plan
                }
                if (initial) totals <- summarize(D, y, w)
                # Keep a predictor only when this is a candidate final step.
                # All earlier native steps return coefficient-sized summaries.
                keep_eta <- last && !batched && is.null(patterns)
                outputs <- c("value", "gradient", if (need_info) "hessian", if (keep_eta) "eta")
                part <- XtX::design_products(design, b, K, outputs = outputs, offset = off)
                part$n <- length(y)
                if (initial) part$totals <- totals
                return(part)
            }
            if (initial) totals <- summarize(D, y, w)
            ## Custom objectives retain whole-batch semantics. Cached
            ## predictors on backtracking need no forward design product.
            eta <- predictor
            if (is.null(eta)) {
                eta <- if (zero) numeric(length(y)) else drop(D %*% b)
                if (!is.null(off)) eta <- eta + off
            }
            if (any(!is.finite(eta))) invalid()
            term <- function(f) {
                v <- f(y, eta)
                if (!is.numeric(v) || length(v) != length(y) || !is.null(dim(v)))
                    stop("Supply one numeric value per row.")
                v <- w * v
                v[w == 0] <- 0
                if (any(!is.finite(v))) invalid()
                v
            }
            value <- sum(term(obj$loss))
            g <- term(obj$gradient)
            h <- if (initial || !fixed) term(obj$hessian)
            if (any(h < 0)) stop("Curvature must be nonnegative.")
            if (!is.finite(value) || any(!is.finite(h))) invalid()
            part <- list(value = value, gradient = drop(crossprod(D, g)), n = length(y))
            if (initial) part$totals <- totals
            ## In memory defer the Gram until a step actually needs it.
            ## A stream must accumulate it while the batch is available.
            if (!batched) part$eta <- eta
            if (initial || !fixed) {
                if (batched || !is.null(patterns)) part$hessian <- gram(D, h) else part$h <- h
            }
            part
        }
        s <- tryCatch(reduce(batch, initial), xo_invalid = function(e) NULL,
                      xtx_invalid_trial = function(e) NULL)
        if (is.null(s)) return(NULL)
        if (!initial && s$n != totals[["n"]]) stop("Row count changed between passes.")
        if (ridge) {
            s$value <- s$value + sum(pen$ridge * b^2) / 2
            s$gradient <- s$gradient + pen$ridge * b
        }
        constant <- if (initial) s$totals[["constant"]] else totals[["constant"]]
        s$dev <- 2 * (s$value + constant)
        if (!is.finite(s$dev) || any(!is.finite(s$gradient)) || any(!is.finite(s$hessian))) return(NULL)
        s
    }
    if (gaussian && batched) {
        ## Keep Newton steps in centered coordinates until reporting the fit.
        q <- xo_gaussian_quadratic(X, y, weights, offset, pen$ridge, prepare)
        passes <- q$passes
        beta <- beta - q$origin
        compression_reason <- "Gaussian moments"
        factorize <- function(s) q$U
        evaluate <- function(b, initial = FALSE, last = FALSE, predictor = NULL) {
            evaluations <<- evaluations + 1L
            r <- drop(q$U %*% b) - q$u
            dev <- q$rss + sum(r*r)
            g <- as.vector(crossprod(q$U, r))
            if (!is.finite(dev) || any(!is.finite(g))) return(NULL)
            list(value = dev / 2, gradient = g, dev = dev, totals = q$totals)
        }
    }
    s <- evaluate(beta, initial = TRUE)
    if (is.null(s)) stop("Invalid initial point. Supply a feasible start.")
    totals <- s$totals
    if (!totals[["positive"]]) stop("No positive-weight rows.")
    converged <- FALSE
    iter <- halves <- 0L
    reason <- "iteration limit"
    ## Cholesky IRLS, with the information from the last step. As in
    ## fastglm's previous-covariance rule, require both a small Fisher
    ## decrement and a small relative change on a full step.
    for (i in seq_len(ctl$maxit)) {
        ## Fixed curvature includes the prior weights and ridge.
        if (i == 1L || !fixed) {
            U <- factorize(s)
            info_beta <- beta
        }
        z <- forwardsolve(t(U), s$gradient)
        step <- backsolve(U, z)
        small <- (batched || i > 1L) && sum(z^2) / (0.1 + abs(s$dev)) < ctl$tol
        accepted <- FALSE
        direction <- NULL
        for (j in 0:ctl$maxit) {
            next_beta <- beta - step
            trial <- evaluate(next_beta, last = small,
                              predictor = if (!is.null(direction)) s$eta - direction)
            if (!is.null(trial)) {
                change <- (trial$dev - s$dev) / (0.1 + abs(trial$dev))
                accepted <- if (!j) change < ctl$tol else
                    trial$dev <= s$dev + 64 * .Machine$double.eps * (1 + abs(s$dev))
            }
            if (accepted || small) break
            step <- step / 2
            if (is.null(kind) && !batched && is.null(patterns)) {
                ## Cache the directional product only on backtracking.
                direction <- if (is.null(direction)) drop(X %*% step) else direction / 2
                if (any(!is.finite(direction))) direction <- NULL
            }
        }
        if (!accepted) {
            converged <- small
            reason <- "step halving failed"
            break
        }
        iter <- i
        halves <- halves + j
        beta <- next_beta
        s <- trial
        if (small && !j && abs(change) < ctl$tol) {
            converged <- TRUE
            break
        }
    }
    if (gaussian && batched) beta <- beta + q$origin
    names(beta) <- colnames(X)
    result <- list(coefficients = beta, method = "reduce", iter = iter, passes = passes,
                   halvings = halves, value = s$value, error = max(abs(s$gradient)),
                   converged = converged, message = if (converged) "converged" else reason,
                   nobs = totals[["positive"]])
    result$evaluations <- evaluations
    result$compressed <- !is.null(patterns)
    result$compression_reason <- compression_reason
    if (result$compressed) result$patterns <- length(patterns$y)
    if (!batched) {
        # An iteration limit, failed step, or compression may leave no
        # predictor for the original rows. Form it only for the final fit.
        result$linear.predictors <- s$eta %||% (drop(X %*% beta) + (offset %||% 0))
    }
    if (!is.null(kind) && kind %in% 1:3 && !ridge) {
        result$deviance <- max(0, s$dev)
        result$information <- information
        if (information == "estimate" && !fixed) U <- factorize(s)
        result$cov.unscaled <- chol2inv(U)
        dimnames(result$cov.unscaled) <- list(names(beta), names(beta))
        df <- result$nobs - p
        estimate <- kind == 1L
        result$dispersion <- if (!estimate) 1 else if (df > 0) result$deviance / df else NaN
        if (keep_weights && !batched && !gaussian) {
            # Recover the row weights of the reported information matrix
            # once, without retaining a vector from each Newton step.
            if (information == "estimate") info_beta <- beta
            if (!is.null(patterns)) {
                plan <- prepared(X)
                kernel <- xo_kernel(kind, y, weights, ctl$delta)
            }
            result$weights <- XtX::design_products(plan, info_beta, kernel, offset = offset,
                                                    outputs = "curvature")$curvature
        }
    }
    class(result) <- c("xtx_reduced", "xtx_optim")
    result
}

#' @export
vcov.xtx_reduced <- function(object, ...) {
    if (is.null(object$cov.unscaled)) stop("Covariance requires an unpenalized likelihood fit.")
    object$cov.unscaled * object$dispersion
}
