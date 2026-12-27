library(XtX)
library(xtx.fit)
set.seed(712)
n <- 2400L
d <- data.frame(g = gl(4, 4, n), x = rep(1:3, length.out = n),
                off = rep(c(.2,-.2), n/2), w = sample(0:4, n, TRUE),
                y = rbinom(n, 1, .45), z = rnorm(n), k = rpois(n, 2))
d$w[d$g == 1 & d$x == 1 & d$off > 0] <- 0
reads <- new.env()
D <- design_matrix(~ x * g, d)
s <- design_matrix(~ x * g, function(i) {
    reads$n <- reads$n + 1L
    d[(i-1L)*300L + seq_len(300L),]
}, n_chunks = 8L, prototype = d)
fit <- function(y, family, compress, src = s) {
    reads$n <- 0L
    optimize_xtx(src, y, family, method = "reduce", weights = "w", offset = "off",
                 control = list(compress = compress, tol = 1e-10, information = "estimate"))
}
for (family in list(gaussian(), poisson(), binomial())) {
    y <- switch(family$family, gaussian = "z", poisson = "k", binomial = "y")
    ref <- fit(y, family, FALSE)
    expect_equal(reads$n, ref$passes * 8L)
    a <- fit(y, family, TRUE)
    expect_true(a$converged)
    if (family$family == "gaussian") {
        expect_false(a$compressed)
        expect_equal(a$compression_reason, "Gaussian moments")
    } else {
        expect_true(a$compressed)
        expect_equal(a$patterns, 24L)
        expect_equal(a$evaluations, a$iter + a$halvings + 1L)
    }
    expect_equal(reads$n, 8L)
    expect_equal(a$passes, 1L)
    expect_equal(a$nobs, sum(d$w > 0))
    expect_equal(coef(a), coef(ref))
    expect_equal(vcov(a), vcov(ref))
    expect_equal(a$value, ref$value)
    expect_equal(a$deviance, ref$deviance)
    mem <- optimize_xtx(D, d[[y]], family, "reduce", weights = d$w, offset = d$off,
                        control = list(compress = TRUE, tol = 1e-10))
    expect_true(mem$compressed)
    expect_equal(coef(mem), coef(ref))
    expect_equal(mem$linear.predictors, drop(D %*% coef(mem)) + d$off)
}
old <- options(xtx.remote_compress_max = 2L)
b <- fit("y", binomial(), TRUE)
options(old)
expect_false(b$compressed)
expect_equal(b$passes, b$evaluations)
expect_equal(reads$n, b$passes * 8L)
expect_equal(coef(b), coef(a))
expect_false(fit("y", "huber", TRUE)$compressed)
counts <- cbind(d$y, sample(0:3,n,TRUE))
x <- as.matrix(D)
a <- optimize_xtx(x, counts, binomial(), "reduce", control = list(compress = TRUE))
b <- optimize_xtx(x, counts, binomial(), "reduce", control = list(compress = FALSE))
expect_true(a$compressed)
expect_equal(coef(a), coef(b))
expect_equal(a$deviance, b$deviance)
expect_equal(vcov(a), vcov(b))
trial <- optimize_xtx(s, "k", poisson(), start = c(-4, rep(0, 7)))
expect_true(trial$compressed && trial$halvings > 0 && trial$converged)
expect_equal(trial$passes, 1L)
if (requireNamespace("duckdb", quietly = TRUE) && requireNamespace("arrow", quietly = TRUE)) {
    con <- DBI::dbConnect(duckdb::duckdb())
    DBI::dbWriteTable(con, "data", d)
    path <- tempfile(fileext = ".parquet")
    DBI::dbExecute(con, sprintf("COPY data TO %s (FORMAT PARQUET)", DBI::dbQuoteString(con, path)))
    for (src in list(design_matrix(~ x*g, con, table = "data", chunk_size = 64L),
                     design_matrix(~ x*g, path, chunk_size = 64L))) {
        z <- fit("y", binomial(), TRUE, src)
        expect_true(z$compressed && z$passes == 1L)
        expect_equal(coef(z), coef(ref))
        expect_equal(vcov(z), vcov(ref))
    }
    DBI::dbDisconnect(con, shutdown = TRUE)
    unlink(path)
}
