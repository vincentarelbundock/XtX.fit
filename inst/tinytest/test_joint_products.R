library(xtx.fit)
library(XtX)
set.seed(366)
n <- 1021L
d <- data.frame(x = rnorm(n), f = gl(4, 3, n), w = sample(1:3, n, TRUE), off = rnorm(n, sd = .1))
X <- design_matrix(~ x*f, d)
M <- as.matrix(X)
for (fam in list(binomial(), poisson(), gaussian())) {
    d$y <- switch(fam$family, binomial = rbinom(n, 1, plogis(d$x * .2)),
                  poisson = rpois(n, exp(.2*d$x)), gaussian = rnorm(n))
    ref <- glm(y ~ x*f, data = d, family = fam, weights = w, offset = off,
               control = glm.control(epsilon = 1e-12))
    bare <- glm_xtx(y ~ x*f, family = fam, data = d, optimizer = "reduce")
    unit <- glm_xtx(y ~ x*f, family = fam, data = d, weights = rep(1, n), optimizer = "reduce")
    expect_identical(coef(bare), coef(unit))
    expect_identical(vcov(bare), vcov(unit))
    expect_identical(bare$deviance, unit$deviance)
    expect_identical(bare$iter, unit$iter)
    for (A in list(X, M)) {
        fit <- optimize_xtx(A, d$y, fam, "newton", weights = d$w, offset = d$off)
        expect_true(fit$converged)
        expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
        expect_equal(fit$linear.predictors, as.vector(M %*% coef(fit)) + d$off, check.attributes = FALSE)
        last <- optimize_xtx(A, d$y, fam, "reduce", weights = d$w, offset = d$off,
                            control = list(maxit = 1L))
        expect_equal(last$linear.predictors, as.vector(M %*% coef(last)) + d$off, check.attributes = FALSE)
    }
    fit <- glm_xtx(y ~ x*f, data = d, family = fam, weights = w, offset = off)
    nd <- d[41:66, ]
    nd$x[3L] <- NA
    for (data in list(NULL, nd)) for (type in c("link", "response")) {
        a <- predict(fit, newdata = data, se.fit = TRUE, type = type)
        b <- if (is.null(data)) predict(ref, se.fit = TRUE, type = type) else
            predict(ref, newdata = data, se.fit = TRUE, type = type)
        expect_equal(a$fit, b$fit, tolerance = 1e-6)
        expect_equal(a$se.fit, b$se.fit, tolerance = 1e-5)
        expect_equal(a$residual.scale, b$residual.scale, tolerance = 1e-6)
    }
}
# Backtracking a Poisson step must not materialize invalid trial derivatives.
fit <- optimize_xtx(X, rep(1, n), "poisson", "newton", start = c(-10, numeric(ncol(X)-1)))
expect_true(fit$converged)
expect_equal(fit$linear.predictors, numeric(n), tolerance = 1e-6, check.attributes = FALSE)

# First-order steps use the gradient and objective at the same
# accepted point. Check that the ridge and lasso terms enter exactly once.
w <- d$w
w[seq(1L, n, 7L)] <- 0
for (method in c("lbfgs", "fista")) {
    alpha <- if (method == "fista") 0.4 else 0
    scale <- c(0, rep(1, ncol(M) - 1L))
    penalty <- list(lambda = 5, alpha = alpha)
    for (kind in c("logistic", "poisson")) {
        y <- if (kind == "logistic") rbinom(n, 1, .4) else rpois(n, 1)
        for (A in list(X, M)) {
            fit <- optimize_xtx(A, y, kind, method, weights = w, offset = d$off,
                                penalty = penalty, control = list(tol = 1e-5))
            expect_true(fit$converged)
            b <- coef(fit)
            eta <- drop(M %*% b) + d$off
            mu <- if (kind == "logistic") plogis(eta) else exp(eta)
            a <- if (kind == "logistic") log1p(exp(eta)) else mu
            z <- list(value = sum(w * (a - y * eta)), gradient = w * (mu - y))
            expect_equal(fit$linear.predictors, eta, check.attributes = FALSE)
            expect_equal(fit$value, z$value + 5 * sum(scale * ((1-alpha)*b^2/2 + alpha*abs(b))))
            g <- drop(crossprod(M, z$gradient)) + 5 * (1-alpha) * scale * b
            shifted <- b - g
            prox <- sign(shifted) * pmax(abs(shifted) - 5 * alpha * scale, 0)
            expect_true(max(abs(prox - b)) <= 1.01e-5)
        }
    }
    expect_error(optimize_xtx(X, rep(1, n), "poisson", method,
                              start = c(1000, numeric(ncol(X)-1L))), "Invalid initial")
}

# The tail probability survives rounding of plogis(40) to one. Keep
# fractional responses, zero weights and the exact Huber cutoff covered.
rows <- xtx.fit:::xo_rows(2L, c(0, 1, .75, 0), c(1, 1, 2, 0), 1)
e <- c(-40, 40, 0, 1000)
s <- rows(e)
expect_true(s$gradient[1] > 0 && s$gradient[2] < 0)
expect_true(all(s$hessian[1:2] > 0))
expect_equal(s$gradient[3:4], c(-.5, 0))
expect_equal(s$hessian[3:4], c(.5, 0))
X <- design_matrix(~ x, data.frame(x = e))
for (second in c(FALSE, TRUE)) {
    a <- xtx.fit:::xo_products(X, c(0, 1), rows, NULL, second)
    expect_equal(a$value, s$value)
    expect_equal(a$gradient, as.vector(crossprod(X, s$gradient)))
    if (second) expect_equal(a$hessian, crossprod(X, s$hessian * X)) else expect_null(a$hessian)
}
h <- xtx.fit:::xo_rows(4L, numeric(3), NULL, 1)(c(-1, 0, 1))
expect_equal(h$hessian, c(0, 1, 0))
