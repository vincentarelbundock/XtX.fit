# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-row-kernel.R results.csv
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
set.seed(204)
n <- 100000L
d <- data.frame(x = rnorm(n), g = factor(sample.int(50L, n, TRUE)))
y <- rbinom(n, 1, plogis(.3 + d$x/5))
w <- runif(n)
X <- list(dense = cbind(1, matrix(rnorm(n*29L), n)), slopes = design_matrix(~ x*g, d))
K <- row_kernel(binomial(), y, w)
F <- function(eta, rows, order) {
    z <- y[rows]
    a <- w[rows]
    list(value = sum(a*(pmax(eta, 0) - eta*z + log1p(exp(-abs(eta))))),
         gradient = a*(plogis(eta) - z), hessian = a*dlogis(eta))
}
compare <- function(name) {
    D <- X[[name]]
    plan <- design_prepare(D)
    b <- runif(ncol(D), -.1, .1)
    native <- function() design_eval(plan, b, K)
    callback <- function() design_eval(plan, b, F)
    fit <- function() optimize_xtx(D, y, binomial(), "reduce", weights = w)
    ref <- callback()
    val <- native()
    stopifnot(isTRUE(all.equal(val, ref, tolerance = 1e-8)), fit()$converged)
    times <- microbenchmark(native = native(), callback = callback(), fit = fit(), times = 9L)
    ms <- tapply(times$time/1e6, times$expr, median)
    data.frame(design = name, n, p = length(b), native_ms = ms[["native"]],
               callback_ms = ms[["callback"]], speedup = ms[["callback"]] / ms[["native"]],
               fit_ms = ms[["fit"]])
}
args <- commandArgs(TRUE)
res <- do.call(rbind, lapply(names(X), compare))
print(res)
if (length(args)) write.csv(res, args[[1L]], row.names = FALSE)
