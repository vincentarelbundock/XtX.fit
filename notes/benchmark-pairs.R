# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript notes/benchmark-pairs.R results.csv
library(XtX)
library(xtx.fit)
library(microbenchmark)
options(xtx.threads = 1L)
set.seed(83)
n <- 100000L
w <- runif(n, .25, 1)
y <- rnorm(n)
compare <- function(type) {
    L <- switch(type, repeated = 100L, diffuse = 400L, slopes = 80L, unique = 5000L, weak = 300L)
    d <- data.frame(
        a = factor(sample.int(L, n, TRUE)),
        b = factor(sample.int(L, n, TRUE)),
        g = factor(sample.int(L, n, TRUE)),
        x = rnorm(n)
    )
    if (type == "weak") {
        d$b <- d$a
        mov <- sample.int(n, round(.03 * n))
        d$b[mov] <- sample(d$a, length(mov))
    }
    X <- design_matrix(if (type == "slopes") ~ (a + b + g) * x else ~ a + b + g, d)
    A <- gram_operator(X, w)
    fit <- function(cells = TRUE) {
        optimize_xtx(
            X,
            y,
            weights = w,
            method = "pcg",
            control = list(tol = 1e-6, cells = cells)
        )
    }
    rows <- fit(FALSE)
    auto <- fit()
    err <- max(abs(coef(rows) - coef(auto)))
    score <- function(b) max(abs(crossprod(X, w * (drop(X %*% coef(b)) - y))))
    residual <- max(score(rows), score(auto))
    stopifnot(rows$converged, auto$converged, err < 1e-5, residual < 1e-6)
    gc()
    tm <- microbenchmark(rows = fit(FALSE), auto = fit(), times = 7L)
    ms <- tapply(tm$time / 1e6, tm$expr, median)
    data.frame(
        case = type,
        n,
        p = ncol(X),
        representation = if (!A$compact) {
            "rows"
        } else if (is.null(A$cells)) {
            "pairs"
        } else {
            "joint"
        },
        rows_ms = ms[["rows"]],
        auto_ms = ms[["auto"]],
        rows_cg = rows$cg_iter,
        auto_cg = auto$cg_iter,
        max_coef_diff = err,
        max_score = residual
    )
}
out <- do.call(rbind, lapply(c("repeated", "diffuse", "slopes", "unique", "weak"), compare))
print(out)
args <- commandArgs(TRUE)
if (length(args)) {
    write.csv(out, args[1L], row.names = FALSE)
}
