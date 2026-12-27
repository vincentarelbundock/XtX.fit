# Run in a fresh R session with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
set.seed(930)
n <- 120000L
d <- data.frame(x = rnorm(n, 2), g = factor(sample.int(30, n, TRUE)), h = factor(sample.int(20, n, TRUE)), z = rnorm(n))
w <- runif(n, .1, 2)
y <- rnorm(n)
d$s <- rnorm(n)
d$t <- runif(n)
logit <- identical(Sys.getenv("FAMILY"), "logit")
if (logit) {
    y <- rbinom(n, 1, plogis(.2 * d$x - .3 * d$z))
}
forms <- list(
    single = ~ g * x,
    additive = ~ (g + h) * x,
    crossed = ~ g * h * x,
    slopes = ~ g * h * (x + z),
    polynomial = ~ g * h * poly(x, 2),
    shared = ~ g * h * (x + z) + s + t,
    spline = ~ g * h * splines::ns(x, 3) + s
)
one <- function(key) {
    X <- design_matrix(forms[[key]], d)
    objective <- if (logit) binomial() else "least_squares"
    method <- if (logit) "newton_cg" else "pcg"
    run <- function() optimize_xtx(X, y, objective, method = method, weights = w, control = list(tol = 1e-6))
    a <- run()
    eta <- drop(X %*% coef(a))
    mu <- if (logit) plogis(eta) else eta
    err <- max(abs(crossprod(X, w * (mu - y))))
    stopifnot(a$converged, err < 1e-6)
    gc()
    time <- median(microbenchmark(run(), times = as.integer(Sys.getenv("REPS", "7")))$time) / 1e6
    out <- data.frame(key, n, p = ncol(X), cg = a$cg_iter, ms = time, score = err)
    print(out)
    out
}
args <- commandArgs(TRUE)
keys <- if (length(args) > 1L) args[-1L] else names(forms)
out <- do.call(rbind, lapply(keys, one))
if (length(args)) {
    write.csv(out, args[1L], row.names = FALSE)
}
