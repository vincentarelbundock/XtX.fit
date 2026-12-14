## lm_xtx() on remote data: agreement with lm().
if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE))
    exit_file("duckdb is not installed")
source("helpers.R")
library(XtX)
library(xtx.fit)

con <- test_con()
same <- function(a, b, tol = 1e-7) isTRUE(all.equal(unname(a), unname(b), tolerance = tol))

set.seed(42)
n <- 3000
d <- data.frame(
    xd = sample(1:5, n, TRUE),
    xc = rnorm(n),
    f1 = sample(c("b", "a", "c", "d"), n, TRUE),
    f2 = factor(sample(c("u", "v", "w"), n, TRUE), levels = c("w", "u", "v", "unused")),
    lg = sample(c(TRUE, FALSE), n, TRUE),
    w = runif(n, 0.5, 2),
    cl = sample(1:30, n, TRUE),
    id = seq_len(n))
d$y <- d$xd + d$xc + as.integer(factor(d$f1)) + rnorm(n)
d$xs <- 100 * d$xc + 1e7  # far from zero, not aliased by lm()
d$xt <- d$xc + 1e7        # so close to aliased that lm() drops it
d$xd7 <- d$xd + 1e7
d$f3 <- d$f1              # aliased with f1
d$y[c(3, 50)] <- NA
d$f1[7] <- NA
d$xc[9] <- NaN
d$w[11] <- 0
DBI::dbWriteTable(con, "d", d)
dd <- DBI::dbReadTable(con, "d")

check_fit <- function(f, l, info, tol = 1e-7, extra_levels = FALSE) {
    if (extra_levels) {
        ## Known difference (documented in ?remote_fits): remotely, a level of an ENUM (factor) column that no row has stays in the design (an
        ## extra aliased NA coefficient; lm() drops it): compare the coefficients of lm()
        nm <- names(coef(l))
        expect_true(all(is.na(coef(f)[setdiff(names(coef(f)), nm)])), info = paste(info, "extra levels"))
        expect_true(same(coef(f)[nm], coef(l), tol), info = paste(info, "coef"))
        expect_true(same(vcov(f)[nm, nm], vcov(l), tol), info = paste(info, "vcov"))
    } else {
        expect_identical(is.na(coef(f)), is.na(coef(l)), info = paste(info, "aliased"))
        expect_true(same(coef(f), coef(l), tol), info = paste(info, "coef"))
        expect_true(same(vcov(f), vcov(l), tol), info = paste(info, "vcov"))
    }
    expect_true(same(sigma(f), sigma(l), tol), info = paste(info, "sigma"))
    expect_identical(df.residual(f), df.residual(l), info = paste(info, "df"))
    expect_identical(as.numeric(nobs(f)), as.numeric(nobs(l)), info = paste(info, "nobs"))
    expect_true(same(summary(f)$r.squared, summary(l)$r.squared, tol), info = paste(info, "R2"))
    expect_true(same(logLik(f), logLik(l), tol), info = paste(info, "logLik"))
}

formulas <- list(
    y ~ xd + f1 + f2,
    y ~ xd * f2 + lg,
    y ~ poly(xd, 2) + f1,
    y ~ xd7 + f1,
    y ~ f1 + f3 + xd,
    y ~ xc * f1 + f2,
    y ~ xs + f1,
    y ~ xs * f2 + f1,
    y ~ xt + f1,
    y ~ xc + f1 + f3,
    y ~ log(xd) + I(xc^2) + f1)
for (fo in formulas) {
    for (wt in c(FALSE, TRUE)) {
        l <- if (wt) lm(fo, dd, weights = w) else lm(fo, dd)
        info <- paste(deparse(fo), if (wt) "weighted" else "")
        f <- suppressMessages(if (wt) lm_xtx(fo, con, table = "d", weights = w) else lm_xtx(fo, con, table = "d"))
        expect_inherits(f, "xtx_lm")
        check_fit(f, l, info, extra_levels = "f2" %in% all.vars(fo))
    }
}

## weights as a string
check_fit(lm_xtx(y ~ xd + f1, con, table = "d", weights = "w"), lm(y ~ xd + f1, dd, weights = w), "weights string")

## printing
f <- lm_xtx(y ~ xd + f1, con, table = "d")
expect_stdout(print(f), "Coefficients")
expect_stdout(print(summary(f)), "Residual standard error")

## Parquet, and a query as a temporary view
pq <- tempfile(fileext = ".parquet")
DBI::dbExecute(con, sprintf("COPY (SELECT * FROM d) TO '%s' (FORMAT PARQUET)", pq))
dp <- DBI::dbGetQuery(con, sprintf("SELECT * FROM read_parquet('%s')", pq))
check_fit(lm_xtx(y ~ xd + f1, pq), lm(y ~ xd + f1, dp), "parquet")
DBI::dbExecute(con, "CREATE TEMP VIEW d2000 AS SELECT * FROM d WHERE id <= 2000")
check_fit(lm_xtx(y ~ xd + f1, con, table = "d2000"), lm(y ~ xd + f1, dd[dd$id <= 2000, ]), "view")
expect_error(lm_xtx(y ~ xd + f1, con, sql = "SELECT * FROM d"), "Unknown arguments: sql", fixed = TRUE)

## a remote design is not fitted directly: its data and a formula are
D <- design_matrix(y ~ xd + f1, con, table = "d")
expect_error(lm_xtx(D), "not fitted directly")
expect_error(glm_xtx(D, gaussian), "not fitted directly")
expect_error(lm_xtx(y ~ xd, con, table = "d", y = "y"), "`y` applies only")
check_fit(lm_xtx(y ~ xd + f1, con, table = "d", weights = "w"), lm(y ~ xd + f1, dd, weights = w), "weighted")
check_fit(lm_xtx(w ~ xd + f1, con, table = "d"), lm(w ~ xd + f1, dd), "another response")

## errors as lm()
DBI::dbWriteTable(con, "negw", transform(dd, w = -w))
expect_error(lm_xtx(y ~ xd, con, table = "negw", weights = "w"), "negative weights")

## predictions on remote new data: a remote column
f <- lm_xtx(y ~ xd + f1 + f2, con, table = "d")
l <- lm(y ~ xd + f1 + f2, dd)
p <- predict(f, newdata = con, table = "d")
expect_inherits(p, "xtx_column")
p <- as.data.frame(p, keep = "id")
ref <- predict(l, newdata = dd)
expect_true(same(p[[2L]][order(p$id)], ref))
## an in-memory fit scored in the database
fm <- lm_xtx(y ~ xd + f1 + f2, dd)
p2 <- as.data.frame(predict(fm, newdata = con, table = "d"), keep = "id")
expect_true(same(p2[[2L]][order(p2$id)], ref))


## residuals of a remote fit, a remote column: sandwich meats with the
## design of the fit
dk <- dd[stats::complete.cases(dd[c("y", "xc", "f1")]), ]
l <- lm(y ~ xc + f1, dk)
X <- model.matrix(l)
e <- unname(residuals(l))
f <- lm_xtx(y ~ xc + f1, con, table = "d")
R <- residuals(f)
D <- f$data$design
expect_inherits(R, "xtx_column")
expect_true(same(crossprod(D, (R * R) * D), crossprod(X, e^2 * X)))
expect_true(same(design_statistic(R * D, "sum", by = "cl"), rowsum(e * X, dk$cl)))

## the same with a small chunk size and an interaction
set.seed(11)
ds <- data.frame(y = rnorm(300), x = rnorm(300), f = sample(letters[1:4], 300, TRUE),
                 cl = sample(1:12, 300, TRUE))
ds$y[5] <- NA
DBI::dbWriteTable(con, "ds", ds)
dk <- ds[!is.na(ds$y), ]
X <- model.matrix(y ~ x * f, dk)
e <- unname(residuals(lm(y ~ x * f, dk)))
f <- lm_xtx(y ~ x * f, con, table = "ds", engine = "sql", chunk_size = 64)
R <- residuals(f)
D <- f$data$design
expect_equal(dim(D), dim(X))
expect_true(same(crossprod(D, (R * R) * D), crossprod(X, e^2 * X)))
expect_true(same(design_statistic(R * D, "sum", by = "cl"), rowsum(e * X, dk$cl)))
expect_true(max(abs(crossprod(D, R))) < 1e-8)
expect_true(same(as.vector(R), e))
f <- lm_xtx(log(abs(y)) ~ x, con, table = "ds")
expect_true(max(abs(crossprod(f$data$design, residuals(f)))) < 1e-8)

test_con_done(con)
unlink(pq)
