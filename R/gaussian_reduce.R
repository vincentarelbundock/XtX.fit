## Reduce batched Gaussian identity fits to ||U b - u||^2 + rss.
## The same triangle supplies Newton steps, gradient and covariance.
## All row weights and ridge penalties are incorporated exactly once.
xo_gaussian_quadratic <- function(X, y, weights, offset, ridge, prepare) {
    p <- ncol(X)
    origin <- numeric(p)
    inputs <- function(D, y, w, off) {
        a <- prepare(y, w, off, nrow(D))
        z <- a$y
        if (!is.null(a$off)) {
            z <- z - a$off
            z[a$w == 0] <- 0
        }
        list(z = z, w = if (!is.null(w)) a$w,
             totals = c(n = length(z), positive = if (is.null(w)) length(z) else sum(a$w > 0)))
    }
    moments <- function(D, y, w, off) {
        a <- inputs(D, y, w, off)
        z <- a$z
        XtX::design_fuse({
            WD <- if (is.null(a$w)) D else a$w * D
            wz <- if (is.null(a$w)) z else a$w * z
            list(H = crossprod(D, WD), rhs = crossprod(WD, z),
                 yy = sum(z * wz), totals = a$totals)
        })
    }
    ## DuckDB can materialize a complete Arrow result before returning
    ## the first batch. Keep unweighted SQL moments in the database.
    ## Weights need additional validation and positive-row counts.
    sql <- inherits(X, "xtx_remote") && identical(X$engine, "sql") &&
        is.null(X$scale) && is.null(X$evaluated) && is.null(weights) && is.null(offset) &&
        (inherits(y, "xtx_column") || is.character(y) || inherits(y, "SQL"))
    if (sql) {
        response <- if (xf_is_column(y)) y else xf_remote_eval(X, y, environment(), sql_only = TRUE)
        z <- XtX::design_fuse({
            list(xtx = crossprod(X), xty = crossprod(X, response), yty = sum(response^2))
        })
        if (length(z$xty) != p || length(z$yty) != 1L) stop("Supply one response per row.")
        if (!is.finite(z$yty) || any(!is.finite(z$xty)) || any(!is.finite(z$xtx)))
            stop("Non-finite Gaussian moments. Check the response and design.")
        m <- list(H = z$xtx, rhs = as.vector(z$xty), yy = as.numeric(z$yty),
                  totals = c(n = nrow(X), positive = nrow(X)))
    } else {
        m <- XtX::design_reduce(X, moments, y = y, w = weights, off = offset)
        m$rhs <- as.vector(m$rhs)
    }
    if (!m$totals[["positive"]]) stop("No positive-weight rows.")
    H <- m$H
    diag(H) <- diag(H) + ridge
    U <- if (all(is.finite(H))) tryCatch(chol(H), error = function(e) NULL)
    ## Normal equations square the condition number. Replay with QR
    ## when the moment solve or RSS subtraction risks losing half
    ## the precision of a double, including an almost perfect fit.
    safe <- !is.null(U) && isTRUE(rcond(U, triangular = TRUE)^2 > sqrt(.Machine$double.eps))
    if (safe) {
        u <- forwardsolve(t(U), m$rhs)
        rss <- m$yy - sum(u*u)
        safe <- is.finite(rss) && rss >= sqrt(.Machine$double.eps) * m$yy
    }
    if (!safe) {
        ## Tall-skinny QR of [sqrt(W) X, sqrt(W) z] with penalty rows.
        ## Never expand the entire source, even for a very large batch.
        R <- if (any(ridge != 0)) cbind(diag(sqrt(ridge), p), 0)
        first <- TRUE
        update <- function(D, y, w, off) {
            a <- inputs(D, y, w, off)
            # Cap the temporary dense block at about 8 MiB or p rows.
            step <- max(p, floor(2^20 / (p + 1)))
            for (i in seq.int(1L, nrow(D), by = step)) {
                rows <- i:min(nrow(D), i + step - 1)
                if (!is.null(a$w)) rows <- rows[a$w[rows] > 0]
                if (!length(rows)) next
                B <- as.matrix(D[rows, , drop = FALSE])
                # Shift by a known column to preserve small residuals
                # when a large intercept dominates the response.
                if (first && !ridge[1L] && B[1L,1L] == 1)
                    origin[1L] <<- a$z[rows[1L]]
                first <<- FALSE
                B <- cbind(B, a$z[rows] - origin[1L]*B[,1L])
                if (!is.null(a$w)) B <- B * sqrt(a$w[rows])
                R <<- qr.R(qr(rbind(R, B), tol = 0))
            }
            a$totals
        }
        totals <- XtX::design_reduce(X, update, y = y, w = weights, off = offset)
        if (!all(totals == m$totals)) stop("Row count changed between passes.")
        j <- seq_len(p)
        if (nrow(R) < p || any(abs(diag(R)[j]) <=
            p * .Machine$double.eps * sqrt(colSums(R[, j, drop = FALSE]^2))))
            stop("Singular information matrix. Check the design or use a ridge penalty.")
        U <- R[j, j, drop = FALSE]
        u <- R[j, p + 1L]
        rss <- if (nrow(R) > p) R[p + 1L,p + 1L]^2 else 0
    }
    list(U = U, u = u, origin = origin, rss = rss, totals = m$totals, passes = if (safe) 1L else 2L)
}
