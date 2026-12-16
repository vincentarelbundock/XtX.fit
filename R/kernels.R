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

## The sums and counts of the checks of a GLM, over the columns of the fit
## (`cols`, xf_glm_cols()): a named vector, in one pass in C over plain double
## vectors, remotely one query. `maxn`, `slw`, `ly` and `nonint` are only
## those of the families that use them (`cf`), else zero remotely (in memory
## they are computed, and not read).
xf_glm_check_names <- c("n", "nz", "sw", "swy", "maxn", "slw", "nzero", "neg", "infw", "ly", "nonint",
                        "out01", "frac", "frac2", "negy", "nonposy", "zeroy")

xf_c_glm_check_sums <- function(cols, cf, keys) {
    y <- cols$y
    w <- cols$w
    two <- cols$cbind
    if (xf_plain(y) && xf_plain(w) && xf_plain(cols$n) && (!two || (xf_plain(cols$a) && xf_plain(cols$b)))) {
        s <- .Call(C_xf_glm_check_sums, y, w, cols$n, if (two) cols$a, if (two) cols$b)
        return(stats::setNames(s, xf_glm_check_names))
    }
    one <- 0 * y + 1
    zero <- 0 * y
    count <- xf_count
    sums <- list(n = one, nz = count(w != 0), sw = w, swy = w * y,
                 maxn = if (cf$binomial) count(cols$n > 1) else zero,
                 slw = if (cf$aic == "gaussian") xf_ifelse(w > 0, log(w), 0) else zero,
                 nzero = count(w == 0), neg = count(w < 0), infw = count(abs(w) == Inf),
                 ly = if (cf$aic == "inverse.gaussian") xf_ifelse(y > 0, w * log(y), 0) else zero,
                 nonint = if (cf$aic == "poisson") count(y != round(y)) else zero)
    ## the conditions of the checks of this family only (`keys`)
    for (k in keys) {
        sums[[k]] <- count(switch(k,
            out01 = y < 0 | y > 1,
            frac = abs(w * y - round(w * y)) > 0.001,
            frac2 = abs(cols$a - round(cols$a)) > 0.001 | abs(cols$b - round(cols$b)) > 0.001,
            negy = y < 0,
            nonposy = y <= 0,
            zeroy = y == 0))
    }
    stats::setNames(do.call(xf_sums, unname(sums)), names(sums))
}

## The state of a step of xf_irls() at eta and mu: c(the sum of the deviance
## residuals, the number of rows where eta or mu are not valid, the number of
## fitted values numerically at the boundary), in one pass in C over plain
## double vectors, else one query. `cf`: the family on columns.
xf_c_glm_state <- function(y, mu, w, eta, cf) {
    if (xf_plain(y) && xf_plain(mu) && xf_plain(w) && xf_plain(eta)) {
        codes <- c(match(cf$devk, c("gaussian", "binomial", "poisson", "gamma", "qgamma", "invgauss")) - 1L,
                   match(cf$validmu, c("none", "unit", "unit_nf", "positive", "positive_nf")) - 1L,
                   switch(cf$link, inverse = 1L, sqrt = , "1/mu^2" = 2L, 0L),
                   switch(cf$family, binomial = 1L, poisson = 2L, 0L))
        return(.Call(C_xf_glm_state, y, mu, w, eta, codes))
    }
    v <- cf$valid(eta, mu)
    bd <- if (!is.null(cf$boundary)) cf$boundary(mu)
    xf_sums(cf$dev(y, mu, w), if (is.null(v)) 0 else xf_count(v, negate = TRUE), if (is.null(bd)) 0 else bd)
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
