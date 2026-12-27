# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-cells.R results.csv
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
set.seed(930)
n <- 120000L
d <- data.frame(x = rnorm(n, 2), g = factor(sample.int(30,n,TRUE)),
                h = factor(sample.int(20,n,TRUE)))
w <- runif(n, .1, 2)
ys <- list(gaussian = rnorm(n), logit = rbinom(n, 1, plogis(.4*(d$x-2))))
cases <- list(additive = ~ g + h, varying = ~ x*(g+h), factorial = ~ g*h, slopes = ~ x*g*h)
test <- function(key, kind) {
    X <- design_matrix(cases[[key]], d)
    a <- gram_operator(X,w)
    stopifnot(a$compact, a$cells == 600)
    method <- if (kind == "logit") "newton_cg" else "pcg"
    objective <- if (kind == "logit") binomial() else "least_squares"
    run <- function(cells) optimize_xtx(X, ys[[kind]], objective, method,
        weights = w, control = list(tol = 1e-6, cells = cells))
    before <- run(FALSE)
    after <- run(TRUE)
    err <- max(abs(coef(before) - coef(after)))
    e <- drop(X%*%coef(after))
    mu <- if (kind == "logit") plogis(e) else e
    g <- max(abs(crossprod(X, w*(mu-ys[[kind]]))))
    stopifnot(before$converged, after$converged, err < 1e-5, g < 1e-6)
    gc()
    timings <- microbenchmark(rows = run(FALSE), cells = run(TRUE),
                             times = as.integer(Sys.getenv("REPS", "7")))
    ms <- tapply(timings$time/1e6, timings$expr, median)
    z <- data.frame(kind, key, n, p = ncol(X), cells = a$cells, rows_cg = before$cg_iter,
        cells_cg = after$cg_iter, rows_ms = ms[[1L]], cells_ms = ms[[2L]],
        speedup = ms[[1L]]/ms[[2L]], max_diff = err, max_gradient = g)
    print(z)
    z
}
out <- do.call(rbind, lapply(names(ys), function(k)
    do.call(rbind, lapply(names(cases), test, kind = k))))
args <- commandArgs(TRUE)
if (length(args)) write.csv(out, args[1L], row.names = FALSE)
