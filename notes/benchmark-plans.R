# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-plans.R results.csv
# For historical comparison run with previous package libraries and "fits" as second argument.
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
args <- commandArgs(TRUE)
set.seed(438)
n <- 100000L
d <- data.frame(x = rnorm(n), g = factor(sample.int(100, n, TRUE)),
                f = factor(sample.int(60, n, TRUE)))
d$y <- rbinom(n, 1, plogis(.25 + .5 * d$x))
w <- runif(n)
Y <- matrix(rnorm(3*n), n)
dense <- cbind(1, matrix(rnorm(29*n), n))
inputs <- list(dense = dense, factor = design_matrix(~ g, d),
               slopes = design_matrix(~ x * g, d), mixed = design_matrix(~ x * g + f, d))
med <- function(f, times = 9L) median(microbenchmark(f(), times = times)$time)/1e6
compare <- function(name, f, g) {
    stopifnot(isTRUE(all.equal(f(), g(), check.attributes = FALSE, tolerance = 1e-7)))
    gc()
    z <- microbenchmark(separate = f(), planned = g(), times = 9L)
    m <- tapply(z$time/1e6, z$expr, median)
    data.frame(case = name, separate = m[[1L]], planned = m[[2L]], ratio = m[[1L]]/m[[2L]])
}
fit <- function(key) {
    X <- inputs[[key]]
    run <- function(method) optimize_xtx(X, d$y, binomial(), method = method,
        weights = w, penalty = list(lambda = .5), control = list(tol = if (method == "reduce") 1e-11 else 1e-6))
    a <- run("newton_cg")
    ref <- run("reduce")
    err <- max(abs(coef(a) - coef(ref)))
    message(key, " ", err, " ", a$converged, " ", ref$converged)
    stopifnot(a$converged, ref$converged, err < 1e-6)
    data.frame(design = key, p = ncol(X), iter = a$iter, cg = a$cg_iter, err,
               newton_cg_ms = med(function() run("newton_cg")), reduce_ms = med(function() run("reduce")))
}
test <- function(key) {
    X <- inputs[[key]]
    if (is.matrix(X)) X <- design_matrix(X)
    vs <- lapply(1:10, function(i) rnorm(ncol(X)))
    b <- vs[[1L]]
    evaluate <- function() design_fuse({
        e <- X %*% b
        list(gradient = crossprod(X, w * (e - d$y)), diagonal = gram_diagonal(X, w))
    })
    tests <- rbind(
        compare("evaluate", function() {
            e <- drop(X %*% b)
            list(gradient = crossprod(X, w*(e-d$y)), diagonal = gram_diagonal(X,w))
        }, evaluate),
        compare("products", function() list(transpose = crossprod(X,Y), diagonal = gram_diagonal(X,w)),
                function() {
                    A <- gram_operator(X, w, rhs = Y)
                    list(transpose = A$transpose, diagonal = A$diagonal)
                }),
        compare("scores", function() list(transpose = crossprod(X,Y), diagonal = gram_diagonal(X,w),
                                          scores = design_statistic(X, "sum", by = d$f, weights = Y[,1L])),
                function() design_fuse({
                    list(transpose = crossprod(X,Y), diagonal = gram_diagonal(X,w),
                         scores = design_statistic(X, "sum", by = d$f, weights = Y[,1L]))
                })),
        compare("10 products", function() list(gram_diagonal(X,w), lapply(vs, function(v) gram_operator(X,w)$mult(v))),
                function() { A <- gram_operator(X,w); list(A$diagonal, lapply(vs,A$mult)) }))
    data.frame(design = key, tests)
}
fun <- if (length(args) > 1L && args[2L] == "fits") fit else test
res <- do.call(rbind, lapply(names(inputs), fun))
print(res)
if (length(args)) write.csv(res, args[1L], row.names = FALSE)
