library(XtX)
library(xtx.fit)
set.seed(703)
n <- 1000L
d <- data.frame(x = rnorm(n), y = rnorm(n), w = runif(n), off = rnorm(n), f = gl(5,200))
d$w[1:100] <- 0
count <- 0L
stream <- function(f) design_matrix(f, function(i) {
    count <<- count + 1L
    d[(i-1L)*100L + 1:100, ]
}, n_chunks = 10L, prototype = d)
src <- stream(~ x*f)
fit <- function(X = src, ...) optimize_xtx(X, "y", weights = "w", offset = "off", ...)
a <- fit(start = rep(.5, 10L), control = list(information = "estimate"))
ref <- lm(y ~ x*f, d, weights = w, offset = off)
expect_equal(count, 10L)
expect_equal(a$passes, 1L)
expect_equal(a$nobs, 900)
expect_equal(a$evaluations, 1 + a$iter)
expect_true(a$converged && !a$compressed)
expect_equal(coef(a), coef(ref))
expect_equal(vcov(a), vcov(ref))
expect_equal(a$deviance, deviance(ref))
expect_false(fit(control = list(maxit = 1L))$converged)
expect_equal(fit(control = list(compress = FALSE))$passes, 1L)
for (form in list(~ 0 + x, ~ x, ~ x*f)) {
    M <- model.matrix(form,d)
    a <- fit(stream(form), penalty = list(lambda = 1, factor = rep(1, ncol(M))))
    b <- solve(crossprod(M,d$w*M) + diag(ncol(M)), crossprod(M,d$w*(d$y-d$off)))
    expect_equal(coef(a), drop(b), check.attributes = FALSE)
    expect_equal(a$value, (sum(d$w*(d$y-d$off-drop(M%*%b))^2) + sum(b^2))/2)
    expect_error(vcov(a))
}
d$alias <- d$x
expect_error(fit(stream(~ x+alias)), "Singular")
expect_true(fit(stream(~ x+alias), penalty = list(lambda = 1))$converged)

# Near cancellation triggers a QR replay with centered response.
d$y <- 1e9 + 3*d$x + d$off + .01*rnorm(n)
count <- 0L
b <- fit(stream(~ x))
ref <- lm(I((y-off)-1e9) ~ x, d, weights = w)
expect_true(b$converged)
expect_equal(count, 20L)
expect_equal(b$passes, 2L)
expect_equal(b$deviance, deviance(ref), tolerance = 1e-7)
expect_equal(vcov(b), vcov(ref), tolerance = 1e-7)
expect_equal(coef(b)[2L], coef(ref)[2L])
d$y <- 1 + d$off + 2*d$x
a <- fit(stream(~ x))
expect_true(a$converged && a$deviance < 1e-18)
expect_equal(coef(a), c("(Intercept)" = 1, x = 2))
d$w[] <- 0
expect_error(fit(), "positive-weight")

# Exercise single-column QR, a zero column, active levels missing
# from the first batch, and a ridge-stabilized rank deficiency.
d$w[] <- 1
d$off[] <- 0
d$y[] <- 2
a <- fit(stream(~ 1))
expect_equal(a$passes, 2L)
expect_equal(coef(a), c("(Intercept)" = 2))
d$y <- 2*d$x
a <- fit(stream(~ 0 + x))
expect_equal(a$passes, 2L)
expect_equal(coef(a), c(x = 2))
d$zero <- 0
expect_error(fit(stream(~ 0 + zero)), "Singular")
a <- fit(stream(~ 0 + zero), penalty = list(lambda = 1))
expect_equal(coef(a), c(zero = 0))
d$y <- 1e8 + 2*d$x + as.integer(d$f) + rnorm(n)
a <- fit(stream(~ x*f + alias), penalty = list(lambda = 1))
expect_true(a$converged && a$passes == 2L)
expect_equal(unname(coef(a)["x"]), unname(coef(a)["alias"]))

if (requireNamespace("arrow", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
    d$y <- rnorm(n)
    d$w <- runif(n)
    d$off <- rnorm(n)
    con <- DBI::dbConnect(duckdb::duckdb())
    DBI::dbWriteTable(con, "obs", d)
    plain <- lm(y ~ x, d)
    X <- design_matrix(~ x, con, table = "obs")
    direct <- local({
        log <- new.env()
        old <- options(xtx.sql_log = log)
        on.exit(options(old))
        ans <- optimize_xtx(X, "y", method = "reduce")
        expect_true(any(grepl("sum(", tolower(log$sql), fixed = TRUE)))
        ans
    })
    for (a in list(direct,
                   lm_xtx(y ~ x, con, table = "obs", optimizer = "reduce"))) {
        expect_equal(a$passes, 1L)
        expect_equal(coef(a), coef(plain))
        expect_equal(vcov(a), vcov(plain))
        expect_equal(nobs(a), nobs(plain))
        expect_equal(deviance(a), deviance(plain))
    }
    path <- tempfile(fileext = ".parquet")
    DBI::dbExecute(con, sprintf("COPY obs TO %s (FORMAT PARQUET)", DBI::dbQuoteString(con, path)))
    ref <- lm(y ~ x, d, weights = w, offset = off)
    for (X in list(design_matrix(~ x, con, table = "obs", chunk_size = 77L),
                   design_matrix(~ x, path, chunk_size = 222L))) {
        a <- fit(X)
        expect_true(a$converged && a$passes == 1L)
        expect_equal(coef(a), coef(ref))
        expect_equal(vcov(a), vcov(ref))
    }
    DBI::dbDisconnect(con, shutdown = TRUE)
    unlink(path)
}
