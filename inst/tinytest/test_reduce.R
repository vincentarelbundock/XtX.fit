library(XtX)
library(xtx.fit)
set.seed(1)
d <- data.frame(x = rnorm(240), g = factor(rep(1:3, each = 80)), w = sample(0:3, 240, TRUE),
                off = rnorm(240, sd = .1), y = rbinom(240, 1, .45))
D <- design_matrix(~ x * g, d)
read <- function(k) d[(80*k-79):(80*k), ]
stream <- design_matrix(~ x * g, read, n_chunks = 3, prototype = d)
control <- list(tol = 1e-10, maxit = 100)
for (f in list(gaussian(), binomial(), poisson())) {
    ref <- glm(y ~ x * g, f, d, weights = w, offset = off, control = glm.control(epsilon = 1e-10))
    a <- glm_xtx(y ~ x * g, f, d, weights = w, offset = off,
                 optimizer = list(method = "reduce", control = control))
    b <- optimize_xtx(stream, "y", f, weights = "w", offset = "off", control = control)
    expect_true(a$converged && b$converged)
    expect_equal(coef(a), coef(ref), tolerance = 1e-7)
    expect_equal(coef(a), coef(b), tolerance = 1e-8)
    expect_equal(vcov(a), vcov(b), tolerance = 1e-8)
    expect_equal(deviance(b), deviance(ref), tolerance = 1e-8)
    expect_true(is.null(b$linear.predictors))
    expect_equal(b$passes, if (f$family == "gaussian") 1L else 1 + b$iter + b$halvings)
}
a <- optimize_xtx(D, d$y, binomial(), "reduce", control = list(information = "estimate"))
p <- plogis(a$linear.predictors)
expect_equal(vcov(a), solve(crossprod(D, weights = p * (1 - p))))
b <- optimize_xtx(D, cbind(d$y, 1 - d$y), binomial(), "reduce")
expect_equal(coef(a), coef(b))
obj <- list(loss = function(y, e) (y - e)^2/2, gradient = function(y, e) e - y,
            hessian = function(y, e) rep(1, length(e)))
expect_equal(coef(optimize_xtx(stream, "y", obj)), coef(lm(y ~ x * g, d)))
expect_equal(coef(lm_xtx(y ~ x * g, d, optimizer = "reduce")), coef(lm(y ~ x * g, d)))
expect_equal(coef(optimize_xtx(as.matrix(D), d$y, method = "reduce")), coef(lm(y ~ x * g, d)))
expect_error(optimize_xtx(D, d$y, method = "reduce", weights = -d$w))
expect_error(optimize_xtx(D, d$y, method = "reduce", penalty = list(lambda = 1, alpha = 1)))
expect_error(optimize_xtx(matrix(0, 10, 2), 1:10, method = "reduce"), "Singular")
expect_error(optimize_xtx(stream, "y", "quantile"))
expect_error(optimize_xtx(stream, "x", "logistic"))
expect_error(vcov(optimize_xtx(stream, "y", penalty = list(lambda = 1))))
expect_false(optimize_xtx(D, d$y, binomial(), "reduce", control = list(maxit = 1))$converged)
if (requireNamespace("arrow", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
    con <- DBI::dbConnect(duckdb::duckdb())
    DBI::dbWriteTable(con, "d", d)
    path <- tempfile(fileext = ".parquet")
    DBI::dbExecute(con, sprintf("COPY d TO %s (FORMAT PARQUET)", DBI::dbQuoteString(con, path)))
    a <- glm_xtx(y ~ x * g, binomial, d, weights = w, offset = off, optimizer = "reduce")
    b <- glm_xtx(y ~ x * g, binomial, con, table = "d", weights = w, offset = off,
                 chunk_size = 55, optimizer = "reduce")
    z <- glm_xtx(y ~ x * g, binomial, path, weights = w, offset = off,
                 chunk_size = 49, optimizer = "reduce")
    expect_equal(coef(a), coef(b))
    expect_equal(vcov(a), vcov(z))
    DBI::dbDisconnect(con, shutdown = TRUE)
    unlink(path)
}

## Validation shares the initial pass. A poor but finite Poisson start
## forces backtracking, so count reads rather than relying on iter alone.
counter <- new.env()
counter$reads <- 0L
counted <- design_matrix(~ x, function(i) {
    counter$reads <- counter$reads + 1L
    read(i)
}, n_chunks = 3, prototype = d)
trial <- optimize_xtx(counted, "y", poisson(), start = c(-4, 0), control = control)
expect_true(trial$converged && trial$halvings > 0)
expect_equal(trial$passes, 1 + trial$iter + trial$halvings)
expect_equal(counter$reads, 3 * trial$passes)
expect_equal(coef(trial), coef(glm(y ~ x, poisson(), d)), tolerance = 1e-6)

## A cached Gaussian factor includes ridge once and respects weights and offsets.
X <- model.matrix(~ x * g, d)
pen <- list(lambda = .5, factor = rep(1, ncol(X)))
truth <- solve(crossprod(X, d$w * X) + diag(.5, ncol(X)), crossprod(X, d$w * (d$y - d$off)))
for (fit in list(optimize_xtx(D, d$y, method = "reduce", weights = d$w, offset = d$off, penalty = pen),
                 optimize_xtx(stream, "y", weights = "w", offset = "off", penalty = pen))) {
    expect_equal(coef(fit), drop(truth))
}
a <- optimize_xtx(D, d$y, method = "reduce", weights = rep(3, nrow(d)), offset = d$off,
                  control = list(information = "estimate"))
expect_equal(a$cov.unscaled, solve(3 * crossprod(X)))
expect_equal(a$linear.predictors, drop(X %*% coef(a)) + d$off, check.attributes = FALSE)
expect_error(optimize_xtx(stream, "y", weights = "off"), "nonnegative")
expect_error(optimize_xtx(D, d$y, method = "reduce", weights = numeric(nrow(d))), "positive-weight")
expect_error(optimize_xtx(matrix(NA_real_, 4, 1), 1:4, method = "reduce"), "non-finite")

## A user-supplied constant Hessian should be requested only once per batch.
counter$h <- 0L
obj$constant_hessian <- TRUE
obj$hessian <- function(y, e) {
    counter$h <- counter$h + 1L
    rep(1, length(y))
}
a <- optimize_xtx(stream, "y", obj)
expect_equal(counter$h, 3L)
expect_equal(coef(a), coef(lm(y ~ x * g, d)))
obj$constant_hessian <- 1L
expect_error(optimize_xtx(stream, "y", obj))

## A resident fit can reuse the direction over backtracking trials.
a <- optimize_xtx(design_matrix(~ x, d), d$y, poisson(), "reduce", start = c(-4, 0), control = control)
expect_true(a$converged && a$halvings > 1L)
expect_equal(coef(a), coef(trial), tolerance = 1e-8)
expect_equal(a$linear.predictors, drop(model.matrix(~ x, d) %*% coef(a)), check.attributes = FALSE)

## Test native reduction across worker boundaries and incomplete last tiles.
local({
    old <- options(xtx.threads = 1L)
    on.exit(options(old))
    set.seed(52)
    n <- 51007L
    dat <- data.frame(x = rnorm(n), z = runif(n), g = factor(sample.int(8, n, TRUE)))
    y <- as.double(rbinom(n, 1, plogis(.1 + .3*dat$x)))
    off <- runif(n, -.1, .1)
    w <- runif(n)
    w[1:3] <- 0
    for (f in list(~ x + z, ~ x*g, ~ g*x, ~ g, ~ x*z + g)) {
        X <- model.matrix(f, dat)
        A <- design_matrix(f, dat)
        fit <- function(threads) {
            options(xtx.threads = threads)
            optimize_xtx(A, y, binomial(), "reduce", offset = off, weights = w,
                         control = list(information = "estimate", tol = 1e-10))
        }
        a <- fit(1L)
        b <- fit(2L)
        e <- drop(X %*% coef(a)) + off
        mu <- plogis(e)
        expect_true(a$converged && b$converged)
        expect_equal(coef(a), coef(b))
        expect_equal(b$linear.predictors, e, check.attributes = FALSE)
        expect_equal(vcov(b), solve(crossprod(X, (w*mu*(1-mu))*X)))
        expect_equal(gram_operator(A, w)$mult(coef(a)), drop(crossprod(X, w*(e-off))))
    }
})

## Zero-weight observations never evaluate exp(eta) on the active path.
off <- numeric(nrow(d))
off[1] <- 1000
w <- rep(1, nrow(d))
w[1] <- 0
a <- optimize_xtx(D, d$y, poisson(), "reduce", offset = off, weights = w)
expect_true(a$converged && is.finite(a$value))
expect_equal(coef(a), coef(glm(y ~ x*g, poisson(), d[-1, ])), tolerance = 1e-6)
