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
F <- function(eta, rows, order) {
    z <- y[rows]
    a <- w[rows]
    list(value = sum(a*(pmax(eta, 0) - eta*z + log1p(exp(-abs(eta))))),
         d1 = a*(plogis(eta) - z), d2 = a*dlogis(eta))
}
compare <- function(name) {
    D <- X[[name]]
    b <- runif(ncol(D), -.1, .1)
    G <- if (is.matrix(D)) design_matrix(D) else D
    graph <- function() {
        result <- design_fuse({
            eta <- G %*% b
            p <- plogis(eta)
            list(value = sum(w * (log1p(exp(-abs(eta))) + ((1 - (eta < 0)) - y) * eta)),
                 gradient = crossprod(G, w * (p - y)),
                 hessian = crossprod(G, (w * p * (1 - p)) * G))
        })
        result$gradient <- drop(result$gradient)
        result
    }
    separate <- function() {
        z <- F(drop(G %*% b), seq_along(y), 2L)
        list(value = z$value, gradient = drop(crossprod(G, z$d1)),
             hessian = crossprod(G, z$d2 * G))
    }
    fit <- function() optimize_xtx(D, y, binomial(), "reduce", weights = w)
    ref <- separate()
    val <- graph()
    stopifnot(isTRUE(all.equal(val, ref, tolerance = 1e-8)), fit()$converged)
    times <- microbenchmark(graph = graph(), separate = separate(), fit = fit(), times = 9L)
    ms <- tapply(times$time/1e6, times$expr, median)
    data.frame(design = name, n, p = length(b), graph_ms = ms[["graph"]],
               separate_ms = ms[["separate"]], speedup = ms[["separate"]] / ms[["graph"]],
               fit_ms = ms[["fit"]])
}
args <- commandArgs(TRUE)
res <- do.call(rbind, lapply(names(X), compare))
print(res)
if (length(args)) write.csv(res, args[[1L]], row.names = FALSE)
