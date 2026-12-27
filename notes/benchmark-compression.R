# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-compression.R
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
set.seed(731)
compare <- function(repeated) {
    n <- 200000L
    d <- data.frame(x = if (repeated) sample(-9:10, n, TRUE) / 5 else rnorm(n),
                    g = factor(sample.int(20L, n, TRUE)))
    d$y <- rbinom(n, 1, plogis(.25 + d$x / 3))
    reads <- 0L
    reader <- function(i) {
        reads <<- reads + 1L
        d[(i - 1L) * 20000L + seq_len(20000L), ]
    }
    X <- design_matrix(~ x*g, reader, n_chunks = 10L, prototype = d)
    run <- function(compress) {
        reads <<- 0L
        out <- optimize_xtx(X, "y", binomial(), method = "reduce",
                            control = list(tol = 1e-10, compress = compress))
        stopifnot(out$converged, reads == 10L*out$passes)
        out
    }
    ref <- run(FALSE)
    grouped <- run(TRUE)
    stopifnot(grouped$compressed == repeated, ref$iter == grouped$iter,
              max(abs(coef(ref)-coef(grouped))) < 1e-9,
              max(abs(vcov(ref)-vcov(grouped))) < 1e-9,
              abs(ref$deviance-grouped$deviance) < 1e-7)
    times <- microbenchmark(full = run(FALSE), adaptive = run(TRUE), times = 9L)
    ms <- tapply(times$time/1e6, times$expr, median)
    data.frame(n, repeated, patterns = if (repeated) grouped$patterns else NA_integer_,
               full_passes = ref$passes, adaptive_passes = grouped$passes,
               full_ms = ms[["full"]], adaptive_ms = ms[["adaptive"]])
}
res <- rbind(compare(TRUE), compare(FALSE))
print(res)
args <- commandArgs(TRUE)
if (length(args)) write.csv(res, args[1L], row.names = FALSE)
