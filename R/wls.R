## Weighted least squares on a design (in memory or remote), on the QR
## decomposition of 'XtX': qr() of the design with rows scaled by the square
## roots of the weights. The columns kept and aliased follow lm()'s rule
## (pivoting of the columns whose residual norm is below `tol`), and 'XtX'
## centers numeric variables when the design is badly conditioned. The same
## code runs on a design in memory (columns are numeric vectors) and on a
## remote design (columns are remote columns of it).

## xf_wls() fits `z` on the columns of a design by weighted least squares.
##
## `x`: a design (in memory or remote), unscaled. `z`: the response, one
## finite value per row. `w`: weights in the same form (finite and
## non-negative), or NULL. `tol`: the tolerance of qr(). `intercept`:
## whether the model has one (the explained sum of squares `mss` is then
## around the weighted mean, as in summary.lm(), otherwise around zero).
## `sums`: also compute the residual and explained sums of squares (FALSE:
## the solution only, as the steps of a GLM need it).
##
## Returns a list: `coefficients` (named by the columns, NA for aliased
## columns), `rank`, `cov.unscaled` (the inverse of X'WX on the kept
## columns, NA elsewhere; with `cov = FALSE`, instead `factor`, what
## xf_cov_unscaled() computes it from), `nullspace` (for a rank deficient design, a
## basis of the null space of X, one column per aliased column; else NULL),
## `tol` and, with `sums`, `rss` (the weighted residual sum of squares),
## `mss` and `intercept`.
xf_wls <- function(x, z, w = NULL, tol = 1e-7, intercept = TRUE, sums = TRUE, cov = TRUE) {
    p <- ncol(x)
    cn <- colnames(x)
    if (p == 0L) {
        rss <- xf_sums(if (is.null(w)) z^2 else xf_ifelse(w > 0, w * z^2, 0))
        return(list(coefficients = numeric(0), rank = 0L, cov.unscaled = matrix(0, 0, 0), tol = tol, rss = rss,
                    mss = 0, intercept = intercept))
    }
    sw <- if (!is.null(w)) sqrt(w)
    xs <- if (is.null(w)) x else sw * x
    zs <- if (is.null(w)) z else sw * z
    q <- if (inherits(x, "xtx_remote")) qr(xs, tol = tol, y = zs) else qr(xs, tol = tol)
    b <- unname(drop(qr.coef(q, zs)))
    attributes(b) <- NULL
    if (!all(is.finite(b[!is.na(b)]))) stop("NA/NaN/Inf in 'x'", call. = FALSE)
    r <- q$rank
    kp <- q$pivot[seq_len(r)]
    al <- q$pivot[seq_len(p - r) + r]
    R1 <- q$R[seq_len(r), seq_len(r), drop = FALSE]
    out <- list(coefficients = stats::setNames(b, cn), rank = r, tol = tol)
    fac <- list(R1 = R1, kept = kp, names = cn)
    if (cov) out$cov.unscaled <- xf_cov_unscaled(fac) else out$factor <- fac
    if (length(al)) {
        ## X[, al] = X[, kp] B: the null space of X is spanned by [-B; I]
        N <- matrix(0, p, length(al))
        N[cbind(al, seq_along(al))] <- 1
        if (r) N[kp, ] <- -backsolve(R1, q$R[seq_len(r), r + seq_along(al), drop = FALSE])
        out$nullspace <- N
    }
    if (!sums) return(out)
    ## the residual sum of squares from the residuals (one pass), and the
    ## explained one from the total (around the weighted mean with an
    ## intercept, around zero without)
    b0 <- b
    b0[is.na(b0)] <- 0
    e <- z - drop(x %*% b0)
    ## (rows with zero weight count for nothing, whatever their response)
    rss <- xf_sums(if (is.null(w)) e^2 else xf_ifelse(w > 0, w * e^2, 0))
    tss <- if (intercept) xf_tss(z, w) else xf_sums(if (is.null(w)) z^2 else xf_ifelse(w > 0, w * z^2, 0))
    c(out, list(rss = rss, mss = max(tss - rss, 0), intercept = intercept))
}

## The inverse of X'WX on the kept columns (NA elsewhere), from the triangular
## factor of their QR decomposition.
xf_cov_unscaled <- function(fac) {
    p <- length(fac$names)
    V <- matrix(NA_real_, p, p, dimnames = list(fac$names, fac$names))
    if (length(fac$kept)) V[fac$kept, fac$kept] <- chol2inv(fac$R1)
    V
}

## The sum of squares of z around its weighted mean (weights w, or NULL).
xf_tss <- function(z, w) {
    s <- xf_sums(if (is.null(w)) z else w * z, if (is.null(w)) 1 else w)
    d2 <- (z - s[1L] / s[2L])^2
    xf_sums(if (is.null(w)) d2 else xf_ifelse(w > 0, w * d2, 0))
}
