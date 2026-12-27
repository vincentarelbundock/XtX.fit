library(xtx.fit)
library(XtX)

set.seed(314)
n <- 150L
d <- data.frame(x = rnorm(n), g = factor(rep(1:3, each = n / 3)),
                w = sample(0:3, n, TRUE), off = rnorm(n, sd = .1))
d$y <- 1 + d$x + as.integer(d$g) + d$off + rnorm(n)
d$z <- rbinom(n, 1, plogis(.2 + .5 * d$x + d$off))
d$k <- rpois(n, exp(.2 - .1 * d$x + d$off))
D <- design_matrix(~ x * g, d)
X <- model.matrix(~ x * g, d)
ref <- lm(y ~ x * g, d, weights = w, offset = off)
for (m in c("pcg", "newton", "newton_cg", "lbfgs", "fista")) {
    a <- optimize_xtx(D, d$y, method = m, weights = d$w, offset = d$off)
    expect_true(a$converged)
    expect_equal(coef(a), coef(ref), tolerance = 1e-6)
    expect_equal(unname(a$linear.predictors), unname(fitted(ref)), tolerance = 1e-6)
    expect_equal(a$value, deviance(ref) / 2, tolerance = 1e-7)
}
a <- lm_xtx(y ~ x * g, d, weights = w, offset = off, optimizer = "pcg")
expect_equal(coef(a), coef(ref), tolerance = 1e-7)
expect_true(inherits(a, "xtx_optim"))

for (f in list(binomial(), binomial("probit"), poisson())) {
    y <- if (f$family == "poisson") d$k else d$z
    d$response <- y
    ref <- glm(response ~ x * g, f, data = d, weights = w, offset = off,
               control = glm.control(epsilon = 1e-12))
    a <- optimize_xtx(D, y, f, weights = d$w, offset = d$off)
    expect_true(a$converged)
    expect_equal(coef(a), coef(ref), tolerance = 1e-5)
}
a <- glm_xtx(cbind(z, 2 - z) ~ x, binomial, d, offset = off, weights = w,
             optimizer = list(method = "lbfgs", control = list(tol = 1e-6)))
ref <- glm(cbind(z, 2 - z) ~ x, binomial, d, offset = off, weights = w)
expect_equal(coef(a), coef(ref), tolerance = 1e-5)
expect_equal(coef(optimize_xtx(D, cbind(d$z, 2 - d$z), "logistic")),
             coef(glm(cbind(z, 2 - z) ~ x * g, binomial, d)), tolerance = 1e-5)
expect_equal(coef(optimize_xtx(D, d$k, "poisson")),
             coef(glm(k ~ x * g, poisson, d)), tolerance = 1e-5)

custom <- list(loss = function(y, eta) (eta - y)^2 / 2,
               gradient = function(y, eta) eta - y)
a <- optimize_xtx(D, d$y, custom)
expect_equal(a$method, "lbfgs")
expect_equal(coef(a), coef(lm(y ~ x * g, d)), tolerance = 1e-6)
custom$hessian <- function(y, eta) rep(1, length(eta))
expect_equal(coef(optimize_xtx(D, d$y, custom)), coef(a), tolerance = 1e-6)
expect_equal(coef(optimize_xtx(matrix(1, 5, 1), c(0, 0, 0, 0, 100), "huber")), .25)
for (q in c(.25, .5, .75)) {
    a <- optimize_xtx(matrix(1, 5, 1), 1:5, "quantile", control = list(tau = q))
    expect_true(a$converged)
    expect_equal(coef(a), 1 + 4 * q, tolerance = 1e-6)
}

## Closed-form ridge and orthogonal-design proximal solutions.
a <- optimize_xtx(D, d$y, penalty = list(lambda = 3))
expect_equal(coef(a), drop(solve(crossprod(X) + diag(c(0, rep(3, 5))), crossprod(X, d$y))),
             tolerance = 1e-6)
y <- c(3, -4, .1)
a <- optimize_xtx(diag(3), y, penalty = list(lambda = 2, alpha = .5))
expect_equal(coef(a), c(1, -1.5, 0), tolerance = 1e-6)
a <- optimize_xtx(diag(3), y, penalty = list(lambda = 1, alpha = 1, groups = c(1, 1, 2)))
expect_equal(coef(a), c(2.4, -3.2, 0), tolerance = 1e-6)
a <- optimize_xtx(diag(3), y, penalty = list(nonnegative = TRUE))
expect_equal(coef(a), pmax(y, 0), tolerance = 1e-6)
a <- optimize_xtx(D, d$z, "logistic", control = list(maxit = 1))
expect_false(a$converged)
expect_equal(a$iter, 1L)
expect_equal(optimize_xtx(diag(3), y, start = y)$iter, 0L)
expect_error(optimize_xtx(D, -d$y, "poisson"))
expect_error(optimize_xtx(D, d$y, "logistic"))
expect_error(optimize_xtx(D, d$y, weights = -d$w))
expect_error(optimize_xtx(D, d$y, start = 0))
expect_error(optimize_xtx(D, d$y, control = list(maxit = -2)))
expect_error(optimize_xtx(D, d$y, control = list(typo = 1)))
expect_error(optimize_xtx(D, d$y, penalty = list(alpha = 2)))
expect_error(optimize_xtx(D, d$y, "quantile", "lbfgs"))
expect_error(optimize_xtx(D, d$z, "logistic", "pcg"))
expect_error(optimize_xtx(D, d$y, list(loss = sum, gradient = sum)))
expect_error(optimize_xtx(D, d$y, list(loss = sum)))

## Diagonal preconditioning solves disjoint indicators in one step.
wide <- design_matrix(~ 0 + g, data.frame(g = factor(rep(seq_len(5000), 2))))
target <- sin(seq_len(ncol(wide)))
a <- optimize_xtx(wide, rep(target, 2))
expect_equal(a$iter, 1L)
expect_equal(unname(coef(a)), target)

## Direct selection, fallback on rank deficiency, and explicit methods.
expect_equal(optimize_xtx(diag(3), 1:3)$method, "newton")
X <- cbind(1, 1:10, 1:10)
fit <- optimize_xtx(X, 1:10)
expect_equal(fit$method, "pcg")
expect_equal(fit$linear.predictors, as.double(1:10))
expect_error(optimize_xtx(X, 1:10, method = "newton"))
expect_error(optimize_xtx(X, 1:10, control = list(cg_tol = 1)))
expect_error(optimize_xtx(X, 1:10, control = list(preconditioner = "bad")))

## Compare each fused state to the observation-wise reference, including
## a zero weight on a predictor large enough to overflow exp().
nf <- asNamespace("xtx.fit")
e <- c(-2, -.4, 0, 1, 5, 1000)
w <- c(2, 1, .3, 4, 1, 0)
y <- c(1, 0, 0, 1, 0, 1)
r <- e - y
for (k in 1:4) {
    a <- unname(nf$xo_kernel(k, y, w, .75)(e))
    loss <- switch(k, r^2 / 2, pmax(e, 0) - y * e + log1p(exp(-abs(e))),
                   exp(e) - y * e, ifelse(abs(r) < .75, r^2 / 2, .75 * (abs(r) - .375)))
    g <- switch(k, r, plogis(e) - y, exp(e) - y, pmax(-.75, pmin(.75, r)))
    h <- switch(k, rep(1, 6), dlogis(e), exp(e), as.double(abs(r) < .75))
    loss[6] <- g[6] <- h[6] <- 0
    expect_equal(a, list(sum(w * loss), w * g, w * h))
}

## The factor correction is exact for a single indicator block and
## its intercept, including ridge and unequal weights.
set.seed(3)
d <- data.frame(x = rnorm(4000), g = gl(200, 20), h = factor(sample.int(20, 4000, TRUE)))
D <- design_matrix(~ g + h + x, d)
y <- rbinom(4000, 1, plogis(.4 * d$x))
fit <- optimize_xtx(D, y, binomial(), penalty = list(lambda = .3))
fixed <- optimize_xtx(D, y, binomial(), penalty = list(lambda = .3),
                      control = list(adaptive = FALSE))
jacobi <- optimize_xtx(D, y, binomial(), penalty = list(lambda = .3),
                       control = list(preconditioner = "diagonal"))
expect_true(fit$converged && fixed$converged && jacobi$converged)
expect_equal(fit$method, "newton_cg")
expect_equal(coef(fit), coef(fixed), tolerance = 1e-6)
expect_equal(coef(fit), coef(jacobi), tolerance = 1e-6)
expect_true(fit$cg_iter < fixed$cg_iter)
expect_true(fit$cg_iter < jacobi$cg_iter)
A <- design_matrix(~ g, d)
a <- optimize_xtx(A, d$x, weights = runif(4000), penalty = list(lambda = .3))
expect_true(a$converged)
expect_equal(a$cg_iter, 1L)

## The matching intercept and slope blocks admit a joint 2 x 2
## Schur complement. Weights and separate diagonal penalties matter.
A <- design_matrix(~ g * x, d)
w <- runif(nrow(A))
penalty <- list(lambda = .3, factor = runif(ncol(A)))
a <- optimize_xtx(A, y, weights = w, penalty = penalty, method = "pcg")
ref <- optimize_xtx(A, y, weights = w, penalty = penalty, method = "newton")
expect_true(a$converged)
expect_equal(a$cg_iter, 1L)
expect_equal(coef(a), coef(ref), tolerance = 1e-7)

## Crossed cells with a slope. The preconditioner is exact for a
## complete factorial without ridge, even with unequal weights.
set.seed(161)
n <- 6000L
d <- data.frame(x = rnorm(n), a = gl(5, 20, n), b = gl(3, 100, n))
D <- design_matrix(~ x * a * b, d)
w <- runif(n)
y <- rnorm(n)
a <- optimize_xtx(D, y, weights = w, method = "pcg")
b <- optimize_xtx(D, y, weights = w, method = "pcg", control = list(cells = FALSE))
expect_true(a$converged && b$converged)
expect_equal(a$cg_iter, 1L)
expect_equal(coef(a), coef(b), tolerance = 1e-7)
expect_error(optimize_xtx(D, y, method = "pcg", control = list(cells = 2)))

## A common numeric basis per combination, plus a shared covariate.
## Reweighting must rebuild the moments on every Newton iteration.
d$z <- rnorm(n)
d$s <- runif(n)
binary <- rbinom(n, 1, plogis(.3*d$x - .2*d$z))
for (formula in list(~ a*b*(x+z)+s, ~ poly(x,2)*a*b+s)) {
    D <- design_matrix(formula, d)
    a <- optimize_xtx(D, y, weights = w, method = "pcg")
    expect_true(a$converged)
    expect_equal(a$cg_iter, 1L)
    expect_equal(coef(a), coef(lm.wfit(as.matrix(D), y, w)), tolerance = 1e-7)
    b <- optimize_xtx(D, binary, binomial(), weights = w, method = "newton_cg")
    ref <- optimize_xtx(D, binary, binomial(), weights = w, method = "newton")
    expect_true(b$converged && ref$converged)
    expect_equal(coef(b), coef(ref), tolerance = 1e-7)
}

# No fixed column-count cutoffs. Explicit overrides are respected.
set.seed(837)
M <- matrix(rnorm(300*135), 300, 135)
expect_equal(optimize_xtx(M, rnorm(300))$method, "newton")
expect_equal(optimize_xtx(design_matrix(~a, d), y)$method, "pcg")
expect_equal(optimize_xtx(design_matrix(~a, d), y, method = "newton")$method, "newton")
