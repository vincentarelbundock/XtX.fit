## The fused in-memory kernels of the fits (src/kernels.c) give exactly what
## the R expressions they replace give, and the fused primitives
## (R/kernels.R) the same values on other vectors and on remote columns.
source("helpers.R")
library(XtX)
library(xtx.fit)
nf <- asNamespace("xtx.fit")
## (the layers of the fits are internal to xtx.fit: reached through its namespace)
xf_c_irls_working <- nf$xf_c_irls_working
clf <- function(nm) get(paste0("C_", nm), nf)

set.seed(11)
n <- 500L
z <- rnorm(n)
z[c(3, 9)] <- c(NA, NaN)
w <- runif(n)
w[c(5, 7)] <- c(0, NA)

## ifelse() with NA for a missing test: the reference of the kernels
test <- z > 0
r_ifelse <- function(test, yes, no) {
    out <- rep_len(as.double(no), length(test))
    i <- which(test)
    out[i] <- if (length(yes) == 1L) yes else yes[i]
    out[is.na(test)] <- NA
    out
}

## IRLS working columns, Poisson deviance, binomial log densities
mu <- runif(n, 0.05, 3)
eta <- log(mu)
y <- rpois(n, mu) + 0
W <- runif(n)
W[1:3] <- c(0, NA, -1)
v <- mu
me <- pmax(exp(eta), .Machine$double.eps)
k <- .Call(clf("xf_glm_working"), W, eta, mu, y, 0, v, me)
good <- (W > 0) & (me != 0)
expect_identical(k[[1L]], r_ifelse(good, W * me * me / v, 0))
expect_identical(k[[2L]], r_ifelse(good, (eta - 0) + (y - mu) / me, 0))
r_counts <- function(k, W, v, me, good) {
    wp <- !is.na(W) & W > 0
    as.double(c(sum(wp & is.na(v)), sum(wp & !is.na(v) & v == 0), sum(wp & is.na(me)), sum(good, na.rm = TRUE),
      sum(!(is.finite(k[[1L]]) & is.finite(k[[2L]])))))
}
expect_identical(k[[3L]], r_counts(k, W, v, me, good))
## missing variances and d mu / d eta are counted where W > 0 (as glm.fit's
## "NAs in V(mu)" and "NAs in d(mu)/d(eta)" checks)
v2 <- v
v2[c(1, 2, 5, 6)] <- c(NaN, NA, NaN, NA)
me2 <- me
me2[c(3, 7, 8)] <- c(NaN, NaN, NA)
k <- .Call(clf("xf_glm_working"), W, eta, mu, y, 0, v2, me2)
good <- (W > 0) & (me2 != 0)
expect_identical(k[[3L]], r_counts(k, W, v2, me2, good))
expect_identical(k[[3L]][c(1L, 3L)], c(2, 2))
expect_identical(.Call(clf("xf_poisson_dev"), y, mu, W),
                 r_ifelse(y > 0, 2 * W * (y * log(y / mu) - (y - mu)), 2 * mu * W))
p <- runif(n, 0.01, 0.99)
tr <- sample(1:5, n, TRUE) + 0
yb <- rbinom(n, tr, p) / tr
kk <- round(tr * yb)
mm <- round(tr)
expect_identical(.Call(clf("xf_binomial_ll"), tr, yb, W, p),
                 r_ifelse(tr > 0, W / tr, 0) * (lgamma(mm + 1) - lgamma(kk + 1) - lgamma(mm - kk + 1) +
                                                 r_ifelse(kk > 0, kk * log(p), 0) +
                                                 r_ifelse(mm - kk > 0, (mm - kk) * log(1 - p), 0)))

## The fused primitives (R/kernels.R): the kernels on plain doubles,
## the generic code on other vectors (here named ones) and on remote
## columns, with the same values
nmd <- function(x) stats::setNames(x, seq_along(x))
k <- xf_c_irls_working(W, eta, mu, y, 0, v2, me2)
expect_identical(k, .Call(clf("xf_glm_working"), W, eta, mu, y, 0, v2, me2))
kg <- xf_c_irls_working(nmd(W), eta, mu, y, 0, v2, me2)
expect_identical(unname(kg[[1L]]), k[[1L]])
expect_identical(unname(kg[[2L]]), k[[2L]])
expect_identical(kg[[3L]], k[[3L]])
expect_error(xf_c_irls_working(W, eta, mu[-1L], y, 0, v, me), "lengths")
expect_identical(nf$xf_c_poisson_dev(y, mu, W), .Call(clf("xf_poisson_dev"), y, mu, W))
expect_identical(unname(nf$xf_c_poisson_dev(nmd(y), mu, W)), nf$xf_c_poisson_dev(y, mu, W))
expect_identical(nf$xf_c_binomial_ll(tr, yb, W, p), .Call(clf("xf_binomial_ll"), tr, yb, W, p))
expect_identical(unname(nf$xf_c_binomial_ll(nmd(tr), yb, W, p)), nf$xf_c_binomial_ll(tr, yb, W, p))
if (requireNamespace("duckdb", quietly = TRUE)) {
    ## (no missing values: SQL NULL is NA, not NaN, and the kernels count NaN)
    Wp <- abs(W)
    Wp[!is.finite(Wp)] <- 0
    wp <- w
    wp[is.na(wp)] <- 0
    df <- data.frame(w = wp, pw = Wp, eta = eta, mu = mu, y = y, v = v, me = me,
                     tr = tr, yb = yb, p = p)
    con <- test_con()
    DBI::dbWriteTable(con, "fz", df)
    R <- nf$xf_remote_init(design_matrix(~ 1, con, table = "fz"))
    rc <- function(nm) nf$xf_remote_eval(R, as.name(nm), environment())
    km <- xf_c_irls_working(Wp, eta, mu, y, 0, v, me)
    kr <- xf_c_irls_working(rc("pw"), rc("eta"), rc("mu"), rc("y"), 0, rc("v"), rc("me"))
    expect_inherits(kr[[1L]], "xtx_column")
    expect_equal(as.vector(kr[[1L]]), km[[1L]], tolerance = 1e-12)
    expect_equal(as.vector(kr[[2L]]), km[[2L]], tolerance = 1e-12)
    expect_identical(kr[[3L]], km[[3L]])
    expect_equal(as.vector(nf$xf_c_poisson_dev(rc("y"), rc("mu"), rc("pw"))),
                 nf$xf_c_poisson_dev(y, mu, Wp), tolerance = 1e-12)
    expect_equal(as.vector(nf$xf_c_binomial_ll(rc("tr"), rc("yb"), rc("pw"), rc("p"))),
                 nf$xf_c_binomial_ll(tr, yb, Wp, p), tolerance = 1e-12)
    test_con_done(con)
}

## the sums and counts of the checks of a GLM: the kernel against the generic
## code (a name on the response keeps the columns out of the kernel), on values
## that the checks refuse, missing and infinite ones included
all_keys <- c("out01", "frac", "frac2", "negy", "nonposy", "zeroy")
cf <- list(binomial = TRUE, aic = "gaussian")
odd <- c(-1, 0, 0.5, 1, 2.5, NA, NaN, Inf, -Inf)
for (aic in c("gaussian", "poisson", "inverse.gaussian")) {
    for (bad in c(FALSE, TRUE)) {
        cf$aic <- aic
        val <- function(x) if (bad) c(odd, x[-seq_along(odd)]) else x
        cols <- list(y = val(runif(n)), w = rev(val(runif(n))), n = val(rpois(n, 3) + 0),
                     a = val(rpois(n, 3) + 0.5 * (runif(n) < 0.1)), b = rev(val(rpois(n, 3) + 0)), cbind = TRUE)
        slow <- cols
        names(slow$y) <- seq_len(n)
        k <- suppressWarnings(nf$xf_c_glm_check_sums(cols, cf, all_keys))
        g <- suppressWarnings(nf$xf_c_glm_check_sums(slow, cf, all_keys))
        ## (the generic code leaves at zero the sums its family does not read)
        unused <- c(if (aic != "gaussian") "slw", if (aic != "inverse.gaussian") "ly", if (aic != "poisson") "nonint")
        keep <- setdiff(names(g), unused)
        expect_identical(k[keep], g[keep])
    }
}

## the state of a step of IRLS: the kernel against the generic code, for every
## deviance, with values that are not valid, missing and infinite ones included
fams <- list(gaussian(), gaussian("inverse"), binomial(), binomial("probit"), quasibinomial(), poisson(),
             poisson("sqrt"), Gamma(), Gamma("log"), inverse.gaussian(), quasi(variance = "mu^2", link = "log"),
             quasi(variance = "mu(1-mu)", link = "logit"), quasi(variance = "mu", link = "log"))
odd <- c(-1, 0, 1, NA, NaN, Inf, -Inf, 1e-20, 1 - 1e-20)
for (fam in fams) {
    cfam <- nf$xf_column_family(fam)
    for (bad in c(FALSE, TRUE)) {
        m <- runif(n, 0.05, 0.95)
        e <- runif(n, 0.1, 2)
        if (bad) {
            m[seq_along(odd)] <- odd
            e[20L + seq_along(odd)] <- odd
        }
        r <- if (cfam$binomial) rbinom(n, 1, 0.5) + 0 else runif(n, 0.1, 3)
        ww <- runif(n)
        slow <- r
        names(slow) <- seq_len(n)
        k <- suppressWarnings(nf$xf_c_glm_state(r, m, ww, e, cfam))
        g <- suppressWarnings(nf$xf_c_glm_state(slow, m, ww, e, cfam))
        ## (a sum over NA and NaN values is one or the other: the fit only asks
        ## whether the deviance is finite)
        na <- function(x) replace(x, is.na(x), NA_real_)
        expect_identical(na(k), na(g))
    }
}
