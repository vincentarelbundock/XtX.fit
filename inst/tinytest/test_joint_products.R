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
