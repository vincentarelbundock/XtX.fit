# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-wide-operator.R wide.csv
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
args <- commandArgs(TRUE)
set.seed(416)
n <- 200000L
d <- data.frame(x = rnorm(n), g = gl(10000L, 20L))
X <- design_matrix(~ x * g, d)
p <- ncol(X)
w <- runif(n)
penalty <- list(lambda = 1, factor = rep(1, p))
test <- function(logit) {
    y <- if (logit) rbinom(n, 1, plogis(.25 + .5*d$x)) else .5*d$x + rnorm(n)
    method <- if (logit) "newton_cg" else "pcg"
    loss <- if (logit) binomial() else "least_squares"
    run <- function() optimize_xtx(X, y, objective = loss, weights = w,
        method = method, penalty = penalty, control = list(tol = 1e-6))
    a <- run()
    b <- coef(a)
    eta <- drop(X %*% b)
    mu <- if (logit) plogis(eta) else eta
    ## Independent stationarity check using ordinary matrix products.
    gradient <- drop(crossprod(X, w*(mu-y))) + b
    stopifnot(a$converged, max(abs(gradient)) < 1e-6)
    gc()
    elapsed <- median(microbenchmark(run(), times = 7L)$time)/1e6
    data.frame(method, n, p, iter = a$iter, cg = a$cg_iter, max_gradient = max(abs(gradient)),
               ms = elapsed, dense_GB = 8*n*as.double(p)/1e9, gram_GB = 8*p*as.double(p)/1e9)
}
res <- rbind(test(FALSE), test(TRUE))
print(res)
if (length(args)) write.csv(res, args[1L], row.names = FALSE)
