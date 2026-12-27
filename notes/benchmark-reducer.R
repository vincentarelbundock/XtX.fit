# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-reducer.R [results.csv]
# Both fit unpenalized canonical GLMs with Cholesky IRLS, identical starts,
# deviance + Fisher decrement (fastglm rule 2), and matched covariance evaluation points.
# See fastglm 9c68069: R/validation.R, inst/include/glm_base.h and
# src/fit_streaming_glm.cpp. No automatic method selection or CG here.
library(XtX)
library(xtx.fit)
library(fastglm)
library(Matrix)
library(microbenchmark)
options(xtx.threads = 1L)
fastglm_threads(1L)
stopifnot(packageVersion("fastglm") == "0.1.6")
reps <- as.integer(Sys.getenv("XTX_REPS", "7"))
stopifnot(reps >= 1L)
print(sessionInfo())

compare <- function(kind, n, p, family, stream = FALSE) {
    set.seed(2)
    if (kind == "focused") {
        # fastglm README design without an intercept, with common zero starts.
        set.seed(123)
        M <- matrix(rnorm(n * p, sd = 3), n)
        d <- as.data.frame(M)
        f <- reformulate(names(d), intercept = FALSE)
        eta <- drop(M[, 1:25] %*% runif(25, -.1, .1))
    } else if (kind == "dense") {
        d <- as.data.frame(matrix(rnorm(n * (p - 1L)), n))
        f <- reformulate(names(d))
        eta <- .2 + .3 * d$V1 - .2 * d$V2
    } else {
        d <- data.frame(g = factor(sample.int(p / 2L, n, TRUE)), x = rnorm(n))
        f <- ~ g * x
        eta <- drop(as.matrix(sparse.model.matrix(f, d) %*% (rnorm(p) / 4)))
    }
    d$y <- if (kind == "focused") as.numeric(eta > rnorm(n)) else switch(family$family, binomial = rbinom(n, 1, plogis(eta)),
                  poisson = rpois(n, exp(eta)), gaussian = eta + rnorm(n))
    b <- numeric(p)
    tol <- 1e-10
    maxit <- 100L
    if (stream) {
        # Same Parquet reader, same batches. Both build the design inside the timer.
        con <- DBI::dbConnect(duckdb::duckdb(config = list(threads = "1")))
        on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
        stopifnot(DBI::dbGetQuery(con, "SELECT current_setting('threads')")[[1]] == 1)
        rows <- split(seq_len(n), ceiling(seq_len(n) / 100000))
        paths <- vapply(rows, function(i) tempfile(fileext = ".parquet"), "")
        on.exit(unlink(paths), add = TRUE)
        for (i in seq_along(rows)) {
            DBI::dbWriteTable(con, "batch", d[rows[[i]], ], overwrite = TRUE)
            DBI::dbExecute(con, sprintf("COPY batch TO %s (FORMAT PARQUET)", DBI::dbQuoteString(con, paths[i])))
        }
        levels_g <- levels(d$g)
        read <- function(k) {
            a <- DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet(%s)", DBI::dbQuoteString(con, paths[k])))
            if (kind != "dense") a$g <- factor(a$g, levels = levels_g)
            a
        }
        callback <- function(k) {
            a <- read(k)
            list(X = model.matrix(f, a), y = a$y)
        }
        D <- design_matrix(f, read, n_chunks = length(rows), prototype = d[1:10, ])
        y <- "y"
        fg <- function() fastglm_streaming(callback, length(rows), family, method = "llt",
            covariance = "previous", start = b, tol = tol, maxit = maxit)
    } else {
        D <- design_matrix(f, d)
        X <- if (kind != "interaction") model.matrix(f, d) else sparse.model.matrix(f, d)
        stopifnot(identical(colnames(X), colnames(D)))
        y <- d$y
        fg <- function() fastglm(X, y, family, method = "llt", start = b, tol = tol,
            maxit = maxit, inference = "full", covariance = "previous", retain.data = FALSE)
    }
    # The sparse solver does not override can_reuse_factorization().
    # glm_sparse.h::finalize_inference rebuilds at the reported mean
    # even with rule 2. Dense and streamed LLT reuse the previous factor.
    information <- if (!stream && kind == "interaction") "estimate" else "previous"
    xt <- function() optimize_xtx(D, y, family, method = "reduce", start = b,
                                  control = list(tol = tol, maxit = maxit, information = information))
    a <- xt()
    r <- fg()
    err <- max(abs(coef(a) - coef(r)))
    cov_err <- max(abs(vcov(a) - vcov(r)))
    stopifnot(a$converged, r$converged, a$iter == r$iter, err < 1e-7,
              cov_err < 1e-8, abs(a$deviance - r$deviance) < 1e-7 * (1 + abs(r$deviance)))
    if (stream) stopifnot(a$passes == a$iter + 1L, r$passes == a$passes + 1L)
    stopifnot(a$halvings == 0L)
    gc()
    times <- microbenchmark(reduce = vcov(xt()), llt = vcov(fg()), times = reps)
    ms <- tapply(times$time / 1e6, times$expr, median)
    ans <- data.frame(kind, n, p, family = family$family, stream, information, iter = a$iter,
                      passes = if (stream) a$passes else NA,
                      fastglm_passes = if (stream) r$passes else NA, err, cov_err,
                      reduce_ms = ms[["reduce"]], fastglm_ms = ms[["llt"]], ratio = unname(ms[["llt"]] / ms[["reduce"]]))
    print(ans, row.names = FALSE)
    ans
}

out <- list(compare("focused", 10000, 100, binomial()),
            compare("dense", 50000, 30, binomial()),
            compare("dense", 100000, 30, binomial()),
            compare("dense", 100000, 30, poisson()),
            compare("dense", 100000, 30, gaussian()),
            compare("interaction", 50000, 200, binomial()),
            compare("interaction", 100000, 100, binomial()))
if (Sys.getenv("XTX_LARGE") == "true") {
    for (stream in c(FALSE, TRUE)) for (kind in c("dense", "interaction")) {
        out[[length(out) + 1L]] <- compare(kind, 1000000, if (kind == "dense") 10 else 100,
                                         binomial(), stream)
    }
}
args <- commandArgs(TRUE)
if (length(args)) write.csv(do.call(rbind, out), args[1L], row.names = FALSE)
