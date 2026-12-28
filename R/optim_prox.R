## Accelerated proximal gradient with backtracking and adaptive restart.
xo_fista <- function(P, b) {
    ctl <- P$ctl
    prox <- P$pen$prox
    t <- L <- 1
    z <- b
    state <- xo_initial(P, b)
    for (i in 0:ctl$maxit) {
        if (is.null(state)) {
            e <- P$eta(b)
            grad <- P$grad(b, e)
        } else grad <- state$gradient
        err <- max(abs(b - prox(b - grad, 1)))
        if (err <= ctl$tol || i == ctl$maxit) break
        if (is.null(state)) {
            ez <- P$eta(z)
            base <- P$loss(z, ez)
            if (!is.finite(base)) {
                z <- b
                ez <- e
                base <- P$loss(b, e)
                t <- 1
            }
            g <- P$grad(z, ez)
        } else {
            at_z <- if (identical(z, b)) state else P$products(z)
            if (is.null(at_z)) {
                z <- b
                at_z <- state
                t <- 1
            }
            base <- at_z$value
            g <- at_z$gradient
        }
        L <- L * 0.8
        repeat {
            trial <- prox(z - g / L, 1 / L)
            d <- trial - z
            if (is.null(state)) {
                val <- P$loss(trial, P$eta(trial))
            } else {
                candidate <- P$products(trial)
                val <- if (is.null(candidate)) Inf else candidate$value
            }
            slack <- 8 * .Machine$double.eps * max(1, abs(base))
            if (is.finite(val) && val <= base + sum(g * d) + L * sum(d^2) / 2 + slack) break
            L <- 2 * L
            if (!is.finite(L)) return(xo_result(b, i, err, ctl$tol, "line search failed"))
        }
        next_t <- (1 + sqrt(1 + 4 * t^2)) / 2
        if (sum((z - trial) * (trial - b)) > 0) next_t <- 1
        z <- if (next_t == 1) trial else trial + (t - 1) / next_t * (trial - b)
        t <- next_t
        b <- trial
        if (!is.null(state)) state <- candidate
    }
    result <- xo_result(b, i, err, ctl$tol)
    if (!is.null(state)) result$value <- state$value + P$pen$value(b)
    result
}

## Primal-dual hybrid gradient for the exact pinball loss. Its conjugate
## is an indicator of a box. The Frobenius norm bounds the spectral norm,
## giving safe step sizes without a dense matrix or power iteration.
xo_pdhg <- function(P, b) {
    ctl <- P$ctl
    lo <- -ctl$tau * P$w
    hi <- (1 - ctl$tau) * P$w
    project <- function(x) pmax(lo, pmin(hi, x))
    u <- numeric(length(lo))
    step <- 0.99 / max(1, sqrt(sum(XtX::design_products(P$X, outputs = "diag_xtx")$diag_xtx)))
    ridge <- P$pen$ridge
    primal <- step / (1 + step * max(ridge))
    prox <- P$pen$prox
    r <- extrapolated <- P$eta(b) - P$y
    dual_gradient <- numeric(length(b))
    for (i in 0:ctl$maxit) {
        g <- dual_gradient + ridge * b
        err <- max(abs(b - prox(b - g, 1)), abs(u - project(u + r)))
        if (err <= ctl$tol || i == ctl$maxit) break
        u <- project(u + step * extrapolated)
        dual_gradient <- P$trans(u)
        b <- prox(b - primal * (dual_gradient + ridge * b), primal)
        old <- r
        r <- P$eta(b) - P$y
        extrapolated <- 2 * r - old
    }
    xo_result(b, i, err, ctl$tol)
}
