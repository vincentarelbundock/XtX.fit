xo_use_direct <- function(X, ctl) {
    p <- ncol(X)
    ## Keep structured designs implicit. For an already dense X,
    ## a square Gram has no more entries than X when p <= n.
    if (!is.matrix(X) || p > nrow(X)) return(FALSE)
    ## A weighted triangle and Cholesky versus two dense products
    ## per permitted CG iteration. Both costs count multiply-adds.
    n <- as.double(nrow(X))
    n*p*(p+1)/2 + as.double(p)^3/6 <= 2*n*p*ctl$cg_maxit
}

## Solve A d = rhs from zero. Stop early on a singular direction.
xo_pcg <- function(A, rhs, precondition, tol, maxit) {
    d <- numeric(length(rhs))
    r <- rhs
    v <- z <- precondition(r)
    rz <- sum(r * z)
    target <- tol * max(abs(rhs))
    for (i in seq_len(maxit)) {
        Av <- A(v)
        denom <- sum(v * Av)
        if (!is.finite(denom) || denom <= 0) break
        step <- rz / denom
        d <- d + step * v
        r <- r - step * Av
        if (max(abs(r)) <= target) break
        z <- precondition(r)
        next_rz <- sum(r * z)
        v <- z + (next_rz / rz) * v
        rz <- next_rz
    }
    list(direction = d, iter = i)
}

## Armijo search. Direct native Newton carries coefficient-space summaries.
## Other methods reuse one forward product over the line search.
xo_search <- function(P, b, e, d, slope, products = NULL, current = NULL) {
    if (!is.finite(slope) || slope >= 0) return(NULL)
    if (is.null(products)) de <- P$mult(d)
    base <- if (is.null(products)) P$loss(b, e) else current$value
    slack <- 8 * .Machine$double.eps * max(1, abs(base))
    step <- 1
    for (i in seq_len(60L)) {
        trial <- b + step * d
        if (is.null(products)) {
            eta <- e + step * de
            value <- P$loss(trial, eta)
        } else {
            state <- products(trial)
            value <- if (is.null(state)) Inf else state$value
        }
        if (is.finite(value) && value <= base + 1e-4 * step * slope + slack) {
            ## When the expected decrease is below rounding error, the
            ## objective alone can accept oscillations across the optimum.
            ## Check the directional derivative without another X product.
            if (-step * slope <= 100 * slack) {
                deriv <- if (is.null(products)) sum(P$score(eta) * de) + sum(P$pen$ridge * trial * d) else
                    sum(state$gradient * d)
                if (!(deriv <= -0.9 * slope)) {
                    step <- step / 2
                    next
                }
            }
            if (!is.null(products)) return(list(b = trial, state = state))
            return(list(b = trial, eta = eta))
        }
        step <- step / 2
    }
    NULL
}

## A small full-rank problem can use one factorization per step.
## Reject numerically singular systems before taking a Newton step.
xo_direct <- function(H, ridge, g) {
    diag(H) <- diag(H) + ridge
    R <- tryCatch(chol(H), error = function(e) NULL)
    if (is.null(R) || rcond(R, triangular = TRUE) < sqrt(.Machine$double.eps)) return(NULL)
    drop(backsolve(R, forwardsolve(t(R), -g)))
}

xo_newton <- function(P, b, method, auto, quadratic) {
    ctl <- P$ctl
    ridge <- P$pen$ridge
    plan <- NULL
    inner <- 0L
    fixed <- NULL
    products <- state <- e <- NULL
    if (method == "newton" && P$native) {
        plan <- XtX::design_prepare(P$X, cells = ctl$cells)
        products <- function(beta) {
            if (any(!is.finite(beta))) return(NULL)
            keys <- c("value", "gradient", if (is.null(fixed)) "hessian")
            z <- tryCatch(XtX::design_products(plan, beta, P$kernel, offset = P$offset, outputs = keys),
                          xtx_invalid_trial = function(e) NULL)
            if (is.null(z)) return(NULL)
            z$value <- z$value + sum(ridge * beta^2) / 2
            z$gradient <- z$gradient + ridge * beta
            if (is.finite(z$value) && all(is.finite(z$gradient)) && all(is.finite(z$hessian))) z
        }
        state <- products(b)
        if (is.null(state)) stop("Invalid initial point. Supply a feasible start.")
        if (quadratic) fixed <- state$hessian
    } else e <- P$eta(b)
    reason <- "iteration limit"
    for (i in 0:ctl$maxit) {
        ## Native objectives already computed both row derivatives.
        ## Keep the separate calls for user objectives, which can be
        ## stateful and need no curvature at a converged iterate.
        ## A quadratic reuses its operator across refinements. Check
        ## the next score without building the same tables again.
        op <- if (method != "newton") fixed
        if (!is.null(products)) {
            g <- state$gradient
        } else if (method != "newton" && P$native && is.null(op)) {
            if (is.null(plan)) plan <- XtX::design_prepare(P$X, cells = ctl$cells)
            op <- XtX::gram_operator(plan, P$curvature(e), ridge,
                                     blocks = ctl$preconditioner != "diagonal", rhs = P$score(e))
            g <- op$transpose + ridge*b
        } else g <- P$grad(b, e)
        err <- max(abs(g))
        if (i == 0L) initial <- err
        if (err <= ctl$tol || i == ctl$maxit) break
        if (is.null(op) && is.null(products)) h <- P$curvature(e)
        if (method == "newton") {
            H <- if (!is.null(products)) fixed %||% state$hessian else
                if (is.matrix(P$X)) crossprod(P$X, h * P$X) else crossprod(P$X, weights = h)
            d <- xo_direct(H, ridge, g)
            if (is.null(d)) {
                if (!auto) stop("Singular Hessian. Try newton_cg or a ridge penalty.")
                method <- if (quadratic) "pcg" else "newton_cg"
                if (!is.null(products)) {
                    products <- state <- fixed <- NULL
                    e <- P$eta(b)
                    h <- P$curvature(e)
                }
            }
        }
        if (method != "newton") {
            if (is.null(plan)) plan <- XtX::design_prepare(P$X, cells = ctl$cells)
            if (is.null(op)) op <- XtX::gram_operator(plan, h, ridge, blocks = ctl$preconditioner != "diagonal")
            if (quadratic) fixed <- op
            tol <- ctl$cg_tol
            if (ctl$adaptive) {
                ## A quadratic needs just one accurate solve. For nonlinear
                ## losses tighten the forcing term as the gradient shrinks.
                tol <- if (quadratic) min(tol, 0.5 * ctl$tol / err) else
                    max(tol, min(.05, .05 * sqrt(err / initial)))
            }
            cg <- xo_pcg(op$mult, -g, op$precondition, tol, ctl$cg_maxit)
            inner <- inner + cg$iter
            d <- cg$direction
        }
        if (sum(d * g) >= 0) d <- -g
        next_step <- xo_search(P, b, e, d, sum(d * g), products, state)
        if (is.null(next_step)) {
            reason <- "line search failed"
            break
        }
        b <- next_step$b
        e <- next_step$eta
        state <- next_step$state
    }
    result <- xo_result(b, i, err, ctl$tol, reason)
    result$method <- method
    result$cg_iter <- inner
    if (!is.null(state)) result$value <- state$value
    result
}

## Limited-memory BFGS two-loop recursion, newest pair first.
xo_lbfgs <- function(P, b) {
    ctl <- P$ctl
    history <- list()
    e <- P$eta(b)
    g <- P$grad(b, e)
    for (i in 0:ctl$maxit) {
        err <- max(abs(g))
        if (err <= ctl$tol || i == ctl$maxit) break
        q <- g
        alpha <- numeric(length(history))
        for (k in seq_along(history)) {
            pair <- history[[k]]
            alpha[k] <- sum(pair$s * q) / pair$sy
            q <- q - alpha[k] * pair$y
        }
        if (length(history)) {
            last <- history[[1L]]
            q <- q * (last$sy / sum(last$y^2))
        } else {
            q <- q / max(1, err)
        }
        for (k in rev(seq_along(history))) {
            pair <- history[[k]]
            q <- q + pair$s * (alpha[k] - sum(pair$y * q) / pair$sy)
        }
        step <- xo_search(P, b, e, -q, -sum(g * q))
        if (is.null(step)) return(xo_result(b, i, err, ctl$tol, "line search failed"))
        s <- step$b - b
        b <- step$b
        e <- P$eta(b)
        old <- g
        g <- P$grad(b, e)
        y <- g - old
        sy <- sum(s * y)
        if (sy > 1e-12 * sqrt(sum(s^2) * sum(y^2))) {
            history <- c(list(list(s = s, y = y, sy = sy)), history)
            if (length(history) > 10L) history[[11L]] <- NULL
        }
    }
    xo_result(b, i, err, ctl$tol)
}
