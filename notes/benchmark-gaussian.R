# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-gaussian.R results.csv
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
args <- commandArgs(TRUE)
set.seed(75)
compare <- function(p) {
    n <- 200000L
    d <- as.data.frame(matrix(rnorm(n*p), n))
    form <- reformulate(names(d))
    d$y <- 1 + d$V1 + rnorm(n)
    reads <- 0L
    reader <- function(i) {
        reads <<- reads + 1L
        d[(i-1)*20000L + seq_len(20000L),]
    }
    X <- design_matrix(form, reader, n_chunks = 10, prototype = d)
    run <- function() {
        reads <<- 0L
        a <- optimize_xtx(X, "y", gaussian(), method = "reduce", control = list(compress = FALSE, tol = 1e-10))
        stopifnot(a$converged, reads == 10*a$passes)
        a
    }
    a <- run()
    reference <- lm(reformulate(names(d)[seq_len(p)], "y"), data = d)
    err <- max(abs(coef(a) - coef(reference)))
    err_cov <- max(abs(vcov(a) - vcov(reference)))
    stopifnot(err < 1e-8, err_cov < 1e-8, abs(deviance(a)/deviance(reference)-1)<1e-8)
    gc()
    time <- median(microbenchmark(run(), times=7L)$time)/1e6
    data.frame(n, predictors = p, passes = a$passes, err, err_cov, ms = time)
}
out <- rbind(compare(3L),compare(29L))
print(out)
if (length(args)) write.csv(out, args[1L], row.names=FALSE)
