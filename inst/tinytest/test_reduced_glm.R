library(xtx.fit)
set.seed(913)
n <- 360L
d <- data.frame(x = rnorm(n), g = gl(3, 2, n), w = sample(1:3, n, TRUE),
                o = rnorm(n, sd = 0.15))
opt <- list(method = "reduce", control = list(tol = 1e-10))
for (fam in list(binomial(), poisson(), gaussian())) {
    d$y <- switch(fam$family, binomial = rbinom(n, 1, plogis(d$x)),
                  poisson = rpois(n, exp(.3 * d$x)), gaussian = rnorm(n))
    z <- glm_xtx(y ~ x*g, fam, d, weights = w, offset = o, optimizer = opt)
    ref <- glm(y ~ x*g, fam, d, weights = w, offset = o, control = glm.control(epsilon = 1e-11))
    expect_true(inherits(z, "xtx_glm") && inherits(z, "xtx_reduced"))
    expect_false(any(c("model", "data", "x", "design") %in% names(z)))
    expect_true(inherits(z$spec, "xtx_plan"))
    for (k in c("fitted.values", "residuals", "prior.weights", "y", "df.null",
                "df.residual", "rank", "deviance", "null.deviance", "aic"))
        expect_equal(z[[k]], ref[[k]], tolerance = 1e-6, check.attributes = FALSE)
    expect_equal(AIC(z), AIC(ref), tolerance = 1e-6)
    expect_equal(fitted(z), fitted(ref), tolerance = 1e-6)
    expect_equal(predict(z), predict(ref), tolerance = 1e-6)
    expect_equal(z$se, summary(z)$coefficients[, 2L])
    expect_equal(z$cov.unscaled, solve(crossprod(model.matrix(ref), z$weights * model.matrix(ref))))
    for (kind in c("working", "response", "pearson", "deviance"))
        expect_equal(residuals(z, kind), residuals(ref, kind), tolerance = 1e-6)
    expect_error(predict(z, se.fit = TRUE), "newdata")
    nd <- d[1:7, ]
    a <- predict(z, nd, type = "response", se.fit = TRUE)
    b <- predict(ref, nd, type = "response", se.fit = TRUE)
    expect_equal(a$fit, b$fit, tolerance = 1e-6)
    expect_equal(a$se.fit, b$se.fit, tolerance = 1e-5)
}

d$y <- rbinom(n, 1, plogis(d$x))
for (f in list(y ~ x*g, y ~ 0 + x)) {
    z <- glm_xtx(f, binomial, d, optimizer = opt)
    ref <- glm(f, binomial, d)
    expect_equal(z$null.deviance, ref$null.deviance)
    expect_equal(AIC(z), AIC(ref))
    expect_equal(z$prior.weights, rep(1, n))
    expect_equal(z$n, rep(1, n))
    expect_equal(z$cov.unscaled, solve(crossprod(model.matrix(ref), z$weights * model.matrix(ref))))
}
for (k in c(0, 1)) {
    z <- glm_xtx(y ~ 1, binomial, transform(d, y = k), optimizer = opt)
    expect_equal(z$null.deviance, 0)
}
lean <- glm_xtx(y ~ x, binomial, d, optimizer = opt, model = FALSE)
ridge <- glm_xtx(y ~ x, binomial, d, optimizer = c(opt, list(penalty = list(lambda = 1))))
expect_true(is.null(lean$fitted.values) && is.null(lean$weights))
expect_true(is.null(ridge$fitted.values) && is.null(ridge$weights))

# A literal input in do.call() and a local wrapper should not retain data.
wrap <- function(df) glm_xtx(y ~ x*g, binomial, df, optimizer = opt)
for (z in list(wrap(d), do.call(glm_xtx, list(formula = y ~ x*g, family = binomial,
                                              data = d, optimizer = opt)))) {
    expect_true(is.null(z$call$data) || is.name(z$call$data))
    expect_true(is.null(z$frame_call))
    expect_true(identical(environment(z$spec$terms), globalenv()))
    expect_equal(predict(z, d), predict(z))
}
scaled <- function(df) {
    power <- 2
    glm_xtx(y ~ scale(x) + I(x^power), binomial, df, offset = o, optimizer = opt)
}
z <- scaled(d)
expect_false(exists("df", environment(z$terms), inherits = FALSE))
expect_equal(predict(z, d[1:8, ]), predict(z)[1:8])
from_design <- function(df) {
    D <- XtX::design_matrix(~ x*g, df)
    glm_xtx(D, binomial, y = df$y, optimizer = opt)
}
from_vectors <- function(x, y) glm_xtx(y ~ x, binomial, optimizer = opt)
for (z in list(from_design(d), from_vectors(d$x, d$y))) {
    expect_true(is.null(z$data))
    expect_true(identical(environment(z$spec$terms), globalenv()))
    expect_equal(predict(z, d), predict(z))
}

# Grouped outcomes, zero trials, compression and the final information.
d$a <- rbinom(n, 4, .5)
d$b <- 4 - d$a
d$a[1] <- d$b[1] <- 0
opt$control$compress <- TRUE
opt$control$information <- "estimate"
z <- glm_xtx(cbind(a, b) ~ g, binomial, d, weights = w, optimizer = opt)
ref <- glm(cbind(a, b) ~ g, binomial, d, weights = w)
expect_true(z$compressed)
expect_equal(z$prior.weights, d$w * (d$a + d$b))
expect_equal(z$n, d$a + d$b)
expect_equal(z$residuals[1], 0)
expect_equal(z$weights, z$prior.weights * z$fitted.values * (1 - z$fitted.values))
expect_equal(z$null.deviance, ref$null.deviance)
expect_equal(AIC(z), AIC(ref))

d$x[3] <- NA_real_
rownames(d) <- paste0("r", seq_len(n))
z <- glm_xtx(y ~ x, binomial, d, na.action = na.exclude, optimizer = "reduce")
ref <- glm(y ~ x, binomial, d, na.action = na.exclude)
expect_equal(fitted(z), fitted(ref), tolerance = 1e-6)
expect_equal(residuals(z), residuals(ref), tolerance = 1e-6)
expect_equal(predict(z, type = "response"), fitted(z))
