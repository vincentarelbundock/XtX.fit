## Fused primitives of the fitting code: each computes, from columns, what
## the fit needs in one call. In memory, on plain double vectors (no
## attributes), one pass in C (src/kernels.c, whose arithmetic is that of
## the R code below, to the last bit); otherwise (other vectors in memory,
## remote columns) the generics and helpers of utils.R, which build SQL
## remotely. The fits call these and contain no branch on the backend.
##
## Tests: test_kernels.R (in memory and remote, against the generic code).

## The working weights and responses of an iteration of iteratively
## reweighted least squares, with the checks of glm.fit(), in one call: in
## memory one pass in C over plain double vectors, remotely SQL expressions
## and one query for the checks. With good = W > 0 & me != 0, the working
## weights are W me^2 / v and the working responses (eta - off) + (y - mu) /
## me where `good`, 0 elsewhere.
##
## W: the prior weights; eta: the linear predictor (with the offset); mu:
## the fitted means; y: the response; off: the offset (a column, or a
## number such as 0); v: the variance at mu; me: d mu / d eta at eta.
##
## Returns a list: the working weights, the working responses (columns),
## and the counts of rows where W > 0 and v is missing, W > 0 and v == 0,
## W > 0 and me is missing, `good`, and where a working weight or response
## is not finite.
xf_c_irls_working <- function(W, eta, mu, y, off, v, me) {
    if (xf_plain(W) && xf_plain(eta) && xf_plain(mu) && xf_plain(y) && xf_plain(off) &&
        xf_plain(v) && xf_plain(me)) {
        ## (the kernel checks the lengths: 1 or length(eta))
        return(.Call(C_xf_glm_working, W, eta, mu, y, off, v, me))
    }
    good <- (W > 0) & (me != 0)
    w2 <- xf_ifelse(good, W * me * me / v, 0)
    z <- xf_ifelse(good, (eta - off) + (y - mu) / me, 0)
    s <- xf_sums(xf_count((W > 0) & is.na(v)), xf_count((W > 0) & v == 0),
                 xf_count((W > 0) & is.na(me)), xf_count(good),
                 xf_count(is.finite(w2) & is.finite(z), negate = TRUE))
    list(w2, z, s)
}

## The deviance residuals of poisson(): 2 w (y log(y / m) - (y - m)) where
## y > 0, 2 m w elsewhere (`positive`: unused, kept for the callers).
xf_c_poisson_dev <- function(y, m, w, positive = FALSE) {
    if (xf_plain(y) && xf_plain(m) && xf_plain(w)) {
        ## (the kernel checks the lengths: 1 or the longest)
        return(.Call(C_xf_poisson_dev, y, m, w))
    }
    lg <- log
    xf_ifelse(y > 0, 2 * w * (y * lg(y / m) - (y - m)), 2 * m * w)
}

## The weighted binomial log densities of the AIC (as binomial()$aic): m
## trials, y the proportion of successes, w the prior weights, mu the
## means.
xf_c_binomial_ll <- function(m, y, w, mu) {
    if (xf_plain(m) && xf_plain(y) && xf_plain(w) && xf_plain(mu)) {
        ## (the kernel checks the lengths: 1 or the longest)
        return(.Call(C_xf_binomial_ll, m, y, w, mu))
    }
    kk <- round(m * y)
    mm <- round(m)
    xf_ifelse(m > 0, w / m, 0) *
        (lgamma(mm + 1) - lgamma(kk + 1) - lgamma(mm - kk + 1) +
         xf_ifelse(kk > 0, kk * log(mu), 0) + xf_ifelse(mm - kk > 0, (mm - kk) * log(1 - mu), 0))
}
