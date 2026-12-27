# Profile the automatic solver, including wide models that use PCG.
# fastglm is only a coefficient reference here. For matched timings of
# Cholesky against Cholesky, use benchmark-reducer.R.
# From the package root, after installing XtX, xtx.fit and fastglm:
# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-optimizers.R
# Optional first argument: CSV output path. Override repetitions with XTX_REPS.
library(xtx.fit)
library(fastglm)
library(Matrix)
library(microbenchmark)
options(xtx.threads = 1L)
fastglm_threads(1L)
reps <- as.integer(Sys.getenv("XTX_REPS", "5"))
stopifnot(reps > 0L)
print(sapply(c("XtX", "xtx.fit", "fastglm", "Matrix"), function(p) as.character(packageVersion(p))))
print(R.version.string)
print(sessionInfo()$BLAS)

bench <- function(label, d, f, y, fam = gaussian(), sparse = TRUE) {
    force(y)
    # Keep timing randomization independent of the simulated datasets.
    seed <- .Random.seed
    on.exit(assign(".Random.seed", seed, envir = globalenv()))
    build <- if (sparse) Matrix::sparse.model.matrix else stats::model.matrix
    D <- XtX::design_matrix(f, d)
    X <- build(f, d)
    stopifnot(identical(colnames(D), colnames(X)))
    fg <- function(x, method) fastglm(x, y, fam, method = method, inference = "none", retain.data = FALSE)
    fit <- optimize_xtx(D, y, fam)
    auto <- fg(X, "auto")
    llt <- fg(X, "llt")
    error <- max(abs(coef(fit) - coef(auto)), abs(coef(fit) - coef(llt)))
    stopifnot(fit$converged, auto$converged, llt$converged, is.finite(error), error < 1e-6)
    gc()
    timings <- microbenchmark(
        xtx = optimize_xtx(D, y, fam),
        xtx_total = optimize_xtx(XtX::design_matrix(f, d), y, fam),
        times = reps
    )
    ms <- tapply(timings$time / 1e6, timings$expr, median)
    result <- data.frame(label, family = fam$family, n = nrow(D), p = ncol(D), sparse,
                         solver = fit$method, iterations = fit$iter,
                         cg_iter = if (is.null(fit$cg_iter)) NA_integer_ else fit$cg_iter,
                         error, as.list(ms))
    print(result, row.names = FALSE)
    result
}

n <- 50000L
set.seed(10)
d <- data.frame(g = factor(rep(1:500, length.out = n)))
results <- list(bench("factor", d, ~ 0 + g, rnorm(n)),
                bench("factor", d, ~ 0 + g, rbinom(n, 1, .55), binomial()))
d <- data.frame(g = factor(rep(1:5000, length.out = n)))
results[[3]] <- bench("factor", d, ~ 0 + g, rnorm(n))
d <- as.data.frame(matrix(rnorm(n * 29), n))
results[[4]] <- bench("dense", d, ~ ., rnorm(n), sparse = FALSE)
results[[5]] <- bench("dense", d, ~ ., rbinom(n, 1, plogis(d$V1)), binomial(), FALSE)

set.seed(112)
d <- data.frame(g = factor(rep(1:1500, length.out = n)), x = rnorm(n))
y <- d$x + rnorm(n)
results[[6]] <- bench("factor", d, ~ 0 + g, y)
results[[7]] <- bench("factor + x", d, ~ x + g, y)

# fastglm's interaction vignette, generating the response without a dense matrix.
set.seed(2)
d <- data.frame(g = factor(sample.int(100, n, replace = TRUE)), xn = rnorm(n))
eta <- as.vector(sparse.model.matrix(~ g * xn, d) %*% (rnorm(200) / 4))
results[[8]] <- bench("interaction", d, ~ g * xn, rbinom(n, 1, plogis(eta)), binomial())

set.seed(42)
d <- data.frame(x = rnorm(n), g = factor(sample.int(1000, n, TRUE)), t = factor(sample.int(50, n, TRUE)))
y <- d$x + rnorm(1000)[d$g] + rnorm(50)[d$t] + rnorm(n)
results[[9]] <- bench("two-way", d, ~ x + g + t, y)
results[[10]] <- bench("two-way", d, ~ x + g + t, rbinom(n, 1, plogis(.3 * d$x)), binomial())

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) write.csv(do.call(rbind, results), args[1L], row.names = FALSE)
