# The input stage of the formula fits (lm_xtx(), glm_xtx(); in memory and
# on a DuckDB table): every error and warning message, exactly (fixed =
# TRUE), and the error reported when a call has two problems (validation
# order). Messages are the same in memory and remotely:
# * weights: "missing or negative weights not allowed", and "NA/NaN/Inf in
#   'weights'" for weights that are infinite;
# * offsets of the wrong length: "number of offsets is %d, should equal %d
#   (number of observations)";
# * weights with several columns (a matrix): the in-memory error of a design
#   scaled by a vector that is not one value per row.
# A linear model checks its response before its weights and offset; a GLM
# after them in memory (remotely, the response first).
# na.action: na.omit, na.exclude, na.fail and, for a linear model, na.pass
# in memory; remotely na.omit and na.fail only.
if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE))
    exit_file("duckdb is not installed")
source("helpers.R")
library(XtX)
library(xtx.fit)

con <- test_con()
set.seed(1)
n <- 40
d <- data.frame(y = rnorm(n), x = rnorm(n), z = runif(n, 1, 2),
                f = factor(sample(c("a", "b", "c"), n, TRUE)), ch = sample(c("u", "v"), n, TRUE),
                id = rep(1:8, each = 5), cl = rep(1:4, 10),
                k = rpois(n, 2), b1 = rbinom(n, 1, 0.5), w = runif(n, 0.5, 2),
                wneg = c(-1, runif(n - 1)), wzero = 0, stringsAsFactors = FALSE)
d$yna <- d$y
d$yna[3] <- NA
d$wna <- d$w
d$wna[5] <- NA
d$fails <- 3 - d$b1
DBI::dbWriteTable(con, "d", d)

# LM memory
expect_error(lm_xtx(y ~ x, d, weights = wneg),
             "missing or negative weights not allowed", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = wna, na.action = na.pass),
             "missing or negative weights not allowed", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = wzero),
             "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, offset = 1:3),
             "variable lengths differ (found for '(offset)')", fixed = TRUE)
expect_error(lm_xtx(~ x, d, offset = z),
             "The formula has no response.", fixed = TRUE)
expect_error(lm_xtx(yna ~ x, d, na.action = na.pass),
             "NA/NaN/Inf in 'y'", fixed = TRUE)
expect_error(lm_xtx(yna ~ x, d, na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(lm_xtx(ch ~ x, d),
             "The response must be numeric.", fixed = TRUE)
expect_error(lm_xtx(cbind(y, x) ~ z, d),
             "Multivariate responses are not supported.", fixed = TRUE)
expect_error(lm_xtx(~ x, d),
             "The formula has no response.", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, subset = x > 100),
             "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, subset = nosuch > 0),
             "object 'nosuch' not found", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, foo = 1, weights = wneg),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(ch ~ x, d, weights = wneg),
             "The response must be numeric.", fixed = TRUE)
expect_error(lm_xtx(cbind(y, x) ~ z, d, weights = ch),
             "Multivariate responses are not supported.", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, foo = nosuch),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = wneg, subset = x > 100),
             "0 (non-NA) cases", fixed = TRUE)
# na.action functions that remote data cannot apply: refused in memory too,
# before the options of the fit (checks.R, step 2)
nalm <- "`na.action` must be na.omit, na.exclude, na.fail, na.pass."
expect_error(lm_xtx(y ~ x, d, na.action = function(x) stop("custom na")), nalm, fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, na.action = function(x) x, foo = 1), nalm, fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, na.action = "na.nosuch"), nalm, fixed = TRUE)
expect_inherits(lm_xtx(y ~ x, d, na.action = na.pass), "xtx_lm")
expect_inherits(lm_xtx(y ~ x, d, na.action = "na.fail"), "xtx_lm")
expect_error(lm_xtx(~ x, d, foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, foo = 1, weights = ch),
             "Unknown arguments: foo", fixed = TRUE)

# LM remote
expect_error(lm_xtx(y ~ x, con, table = "d", weights = wneg),
             "missing or negative weights not allowed", fixed = TRUE)
narem <- "`na.action` must be na.omit, na.fail."
expect_error(lm_xtx(y ~ x, con, table = "d", weights = wna, na.action = na.pass), narem, fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", na.action = na.exclude), narem, fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", weights = wzero),
             "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(~ x, con, table = "d", offset = z),
             "The formula has no response.", fixed = TRUE)
expect_error(lm_xtx(yna ~ x, con, table = "d", na.action = na.pass), narem, fixed = TRUE)
expect_error(lm_xtx(yna ~ x, con, table = "d", na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(lm_xtx(ch ~ x, con, table = "d"),
             "The response must be numeric.", fixed = TRUE)
expect_error(lm_xtx(ch ~ x, con, table = "d", weights = wneg),
             "The response must be numeric.", fixed = TRUE)
expect_error(lm_xtx(cbind(y, x) ~ z, con, table = "d"),
             "Multivariate responses are not supported.", fixed = TRUE)
expect_error(lm_xtx(cbind(y, x) ~ z, con, table = "d", weights = ch),
             "Multivariate responses are not supported.", fixed = TRUE)
## Known difference: remotely a matrix response gives "`y` must be a column of the design, such as `with(x, y)`." instead of "Multivariate responses are not supported."
## expect_error(suppressMessages(lm_xtx(as.matrix(data.frame(y, x)) ~ z, con, table = "d")),
##              "Multivariate responses are not supported.", fixed = TRUE)
expect_error(lm_xtx(as.matrix(data.frame(y, x)) ~ z, d),
             "Multivariate responses are not supported.", fixed = TRUE)
expect_error(lm_xtx(~ x, con, table = "d"),
             "The formula has no response.", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", subset = x > 100),
             "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", subset = nosuch > 0),
             "object 'nosuch' not found", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", foo = 1, weights = wneg),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", na.action = function(x) x), nalm, fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", na.action = function(x) x, foo = 1), nalm, fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", na.action = "na.nosuch"), nalm, fixed = TRUE)
expect_inherits(lm_xtx(y ~ x, con, table = "d", na.action = "na.fail"), "xtx_lm")
# (unknown arguments first, as in memory)
expect_error(lm_xtx(~ x, con, table = "d", foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", foo = 1, weights = ch),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", weights = wneg, subset = x > 100),
             "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", foo = nosuch),
             "Unknown arguments: foo", fixed = TRUE)

# GLM memory
expect_error(glm_xtx(b1 ~ x, binomial, d, weights = wneg),
             "missing or negative weights not allowed", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, weights = wna, na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(suppressWarnings(glm_xtx(y ~ x, gaussian, d, weights = wzero)),
             "The fit failed: no valid coefficients were found.", fixed = TRUE)
expect_warning(glm_xtx(y ~ x, gaussian, d, weights = wzero),
               "no observations informative at iteration 1", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, offset = 1:3),
             "variable lengths differ (found for '(offset)')", fixed = TRUE)
expect_error(glm_xtx(~ x, gaussian, d, offset = z),
             "The formula has no response.", fixed = TRUE)
expect_error(glm_xtx(~ x, gaussian, d),
             "The formula has no response.", fixed = TRUE)
expect_error(glm_xtx(yna ~ x, gaussian, d, na.action = na.pass),
             "`na.action` must be na.omit, na.exclude, na.fail.", fixed = TRUE)
expect_error(glm_xtx(yna ~ x, gaussian, d, na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(glm_xtx(f ~ x, poisson, d),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(design_matrix(~ x, d), poisson, y = d$f),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(ch ~ x, poisson, d),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(cbind(b1, fails, k) ~ x, binomial, d),
             "A two-column response needs two columns (successes and failures).", fixed = TRUE)
expect_error(glm_xtx(cbind(b1, fails) ~ x, poisson, d),
             "A two-column response (successes and failures) needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(as.Date(k) ~ x, gaussian, d),
             "The response must be numeric, logical or a factor.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, subset = x > 0),
             "Unknown arguments: subset", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, foo = 1, weights = wneg),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(glm_xtx(cbind(b1, fails, k) ~ x, binomial, d, weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(glm_xtx(f ~ x, poisson, d, weights = wneg),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, subset = x > 0, foo = nosuch),
             "Unknown arguments: subset, foo", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, y = 1, na.action = na.pass),
             "`y` applies only when the first argument is a design matrix.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, na.action = na.pass, foo = 1),
             "`na.action` must be na.omit, na.exclude, na.fail.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, "nofamily", d),
             "object 'nofamily' of mode 'function' was not found", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, start = 1),
             "length of 'start' should equal 2 and correspond to initial coefs for c(\"(Intercept)\", \"x\")", fixed = TRUE)

# GLM remote
expect_error(glm_xtx(b1 ~ x, binomial, con, table = "d", weights = wneg),
             "missing or negative weights not allowed", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", weights = wna, na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(suppressWarnings(glm_xtx(y ~ x, gaussian, con, table = "d", weights = wzero)),
             "The fit failed: no valid coefficients were found.", fixed = TRUE)
expect_warning(glm_xtx(y ~ x, gaussian, con, table = "d", weights = wzero),
               "no observations informative at iteration 1", fixed = TRUE)
expect_error(glm_xtx(~ x, gaussian, con, table = "d", offset = z),
             "The formula has no response.", fixed = TRUE)
expect_error(glm_xtx(~ x, gaussian, con, table = "d"),
             "The formula has no response.", fixed = TRUE)
expect_error(glm_xtx(yna ~ x, gaussian, con, table = "d", na.action = na.pass),
             "`na.action` must be na.omit, na.exclude, na.fail.", fixed = TRUE)
expect_error(glm_xtx(yna ~ x, gaussian, con, table = "d", na.action = na.exclude), narem, fixed = TRUE)
expect_error(glm_xtx(yna ~ x, gaussian, con, table = "d", na.action = na.fail),
             "missing values in object", fixed = TRUE)
expect_error(glm_xtx(f ~ x, poisson, con, table = "d"),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(ch ~ x, poisson, con, table = "d"),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_inherits(glm_xtx(f ~ x, binomial, con, table = "d"), "xtx_glm")
expect_error(glm_xtx(cbind(b1, fails, k) ~ x, binomial, con, table = "d"),
             "A two-column response needs two columns (successes and failures).", fixed = TRUE)
expect_error(glm_xtx(cbind(b1, fails) ~ x, poisson, con, table = "d"),
             "A two-column response (successes and failures) needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", subset = x > 0),
             "Unknown arguments: subset", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", foo = 1),
             "Unknown arguments: foo", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", foo = 1, weights = wneg),
             "Unknown arguments: foo", fixed = TRUE)
## (remotely the response is checked first)
expect_error(glm_xtx(cbind(b1, fails, k) ~ x, binomial, con, table = "d", weights = ch),
             "A two-column response needs two columns (successes and failures).", fixed = TRUE)
expect_error(glm_xtx(f ~ x, poisson, con, table = "d", weights = wneg),
             "A factor response needs a binomial family.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", na.action = na.pass, foo = 1),
             "`na.action` must be na.omit, na.exclude, na.fail.", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", start = 1),
             "length of 'start' should equal 2 and correspond to initial coefs for c(\"(Intercept)\", \"x\")", fixed = TRUE)


# Negative weights on a design matrix
Dm <- design_matrix(~ x, d)
expect_error(lm_xtx(Dm, y = d$y, weights = d$wneg),
             "missing or negative weights not allowed", fixed = TRUE)
expect_error(glm_xtx(Dm, binomial, y = d$b1, weights = d$wneg),
             "missing or negative weights not allowed", fixed = TRUE)

# Offsets of the wrong length (a matrix offset), two problems, na.action,
# contrasts, non-numeric offsets and subsets, zero weights
expect_error(lm_xtx(y ~ x, d, offset = cbind(z, z)),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, offset = cbind(z, z)),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", offset = cbind(z, z)),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(lm_xtx(y ~ x + offset(cbind(z, z)), con, table = "d"),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", subset = x > 0, offset = cbind(z, z)),
             sprintf("number of offsets is %d, should equal %d (number of observations)",
                     2L * sum(d$x > 0), sum(d$x > 0)), fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, subset = x > 0, offset = cbind(z, z)),
             sprintf("number of offsets is %d, should equal %d (number of observations)",
                     2L * sum(d$x > 0), sum(d$x > 0)), fixed = TRUE)
## expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", offset = cbind(z, z)),
##              "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
## expect_error(glm_xtx(cbind(b1, fails) ~ x, binomial, con, table = "d", offset = cbind(z, z)),
##              "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, offset = cbind(z, z), weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, offset = cbind(z, z), weights = ch),
             "'weights' must be a numeric vector", fixed = TRUE)
expect_error(glm_xtx(cbind(b1, fails, k) ~ x, binomial, d, offset = cbind(z, z)),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_error(lm_xtx(ch ~ x, d, offset = cbind(z, z)),
             "The response must be numeric.", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = wneg, offset = cbind(z, z)),
             "number of offsets is 80, should equal 40 (number of observations)", fixed = TRUE)
expect_inherits(lm_xtx(y ~ x, d, na.action = na.exclude), "xtx_lm")
expect_inherits(lm_xtx(y ~ x, con, table = "d", na.action = "na.omit"), "xtx_lm")
expect_inherits(suppressWarnings(lm_xtx(y ~ x, d, contrasts = list(f = "nosuch"))), "xtx_lm")
expect_warning(lm_xtx(y ~ x, d, contrasts = list(f = "nosuch")),
               "variable 'f' is absent, its contrast will be ignored", fixed = TRUE)
expect_inherits(suppressWarnings(lm_xtx(y ~ x, con, table = "d", contrasts = list(nosuch = "contr.sum"))), "xtx_lm")
expect_warning(lm_xtx(y ~ x, con, table = "d", contrasts = list(nosuch = "contr.sum")),
               "variable 'nosuch' is absent, its contrast will be ignored", fixed = TRUE)
expect_inherits(suppressWarnings(glm_xtx(y ~ x, gaussian, d, contrasts = list(nosuch = "contr.sum"))), "xtx_glm")
expect_warning(glm_xtx(y ~ x, gaussian, d, contrasts = list(nosuch = "contr.sum")),
               "variable 'nosuch' is absent, its contrast will be ignored", fixed = TRUE)
expect_inherits(suppressWarnings(glm_xtx(y ~ x, gaussian, con, table = "d", contrasts = list(nosuch = "contr.sum"))), "xtx_glm")
expect_warning(glm_xtx(y ~ x, gaussian, con, table = "d", contrasts = list(nosuch = "contr.sum")),
               "variable 'nosuch' is absent, its contrast will be ignored", fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, offset = ch),
             "'offset' must be numeric", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, offset = ch),
             "'offset' must be numeric", fixed = TRUE)
expect_error(lm_xtx(y ~ x, con, table = "d", offset = ch),
             "'offset' must be numeric", fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, con, table = "d", offset = ch),
             "'offset' must be numeric", fixed = TRUE)

# Weights with several columns: one error in both modes, with the number
# of rows used, before the other checks of the weights
wmat <- function(n) sprintf("A design matrix can only be scaled by a number or a numeric vector of length %d (one value per row).", n)
expect_error(lm_xtx(y ~ x, d, weights = cbind(w, w)), wmat(40), fixed = TRUE)
expect_error(suppressMessages(lm_xtx(y ~ x, con, table = "d", weights = cbind(w, w))), wmat(40), fixed = TRUE)
expect_error(lm_xtx(y ~ f, d, weights = cbind(w, w)), wmat(40), fixed = TRUE)
expect_error(suppressMessages(lm_xtx(y ~ f, con, table = "d", weights = cbind(w, w))), wmat(40), fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = cbind(wneg, wneg)), wmat(40), fixed = TRUE)
## expect_error(suppressMessages(lm_xtx(y ~ x, con, table = "d", weights = cbind(wneg, wneg))), wmat(40), fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, subset = x > 0, weights = cbind(w, w)), wmat(sum(d$x > 0)), fixed = TRUE)
## expect_error(suppressMessages(lm_xtx(y ~ x, con, table = "d", subset = x > 0, weights = cbind(w, w))),
##              wmat(sum(d$x > 0)), fixed = TRUE)
expect_error(lm_xtx(yna ~ x, d, weights = cbind(w, w)), wmat(39), fixed = TRUE)
## expect_error(suppressMessages(lm_xtx(yna ~ x, con, table = "d", weights = cbind(w, w))), wmat(39), fixed = TRUE)
expect_error(glm_xtx(y ~ x, gaussian, d, weights = cbind(w, w)), wmat(40), fixed = TRUE)
## expect_error(suppressMessages(glm_xtx(y ~ x, gaussian, con, table = "d", weights = cbind(w, w))), wmat(40), fixed = TRUE)
expect_error(lm_xtx(y ~ x, d, weights = cbind(w, w), offset = cbind(z, z)), wmat(40), fixed = TRUE)
## expect_error(suppressMessages(lm_xtx(y ~ x, con, table = "d", weights = cbind(w, w), offset = cbind(z, z))),
##              wmat(40), fixed = TRUE)
# (a one-column matrix is its column, in both modes)
expect_equal(coef(lm_xtx(y ~ x, d, weights = cbind(w))), coef(lm(y ~ x, d, weights = w)))
expect_equal(coef(suppressMessages(lm_xtx(y ~ x, con, table = "d", weights = cbind(w)))),
             coef(lm(y ~ x, d, weights = w)))

# Columns of the wrong type, by name: the in-memory messages remotely
d3 <- d
d3$lg <- d$b1 == 1
d3$dt <- as.Date("2020-01-01") + seq_len(n)
DBI::dbWriteTable(con, "d3", d3)
expect_inherits(lm_xtx(lg ~ x, d3), "xtx_lm")
expect_inherits(lm_xtx(lg ~ x, con, table = "d3"), "xtx_lm")
# cbind() of one column is that column, in both modes
expect_equal(coef(glm_xtx(cbind(b1) ~ x, binomial, con, table = "d")), coef(glm_xtx(cbind(b1) ~ x, binomial, d)))
expect_equal(coef(glm_xtx(cbind(b1) ~ x, binomial, d)), coef(glm(b1 ~ x, binomial, d)))

# Missing or infinite weights on a design matrix (no rows are dropped)
Dm <- design_matrix(~ x, d)
expect_error(glm_xtx(Dm, gaussian, y = d$y, weights = d$wna), "missing or negative weights not allowed", fixed = TRUE)
expect_error(lm_xtx(Dm, y = d$y, weights = d$wna), "missing or negative weights not allowed", fixed = TRUE)
expect_error(glm_xtx(Dm, gaussian, y = d$y, weights = replace(d$w, 5, Inf)), "NA/NaN/Inf in 'weights'",
             fixed = TRUE)

# No complete rows: lm()'s error on every path
d0 <- d
d0$allna <- NA_real_
DBI::dbWriteTable(con, "d0", d0)
expect_error(lm_xtx(allna ~ x, d0), "0 (non-NA) cases", fixed = TRUE)
expect_error(lm_xtx(allna ~ x, con, table = "d0"), "0 (non-NA) cases", fixed = TRUE)
expect_error(glm_xtx(allna ~ x, gaussian, d0), "0 (non-NA) cases", fixed = TRUE)
expect_error(glm_xtx(allna ~ x, gaussian, con, table = "d0"), "0 (non-NA) cases", fixed = TRUE)

# What a fit keeps from its input, per path (names, not order).
d2 <- d
d2$k[4] <- NA
DBI::dbWriteTable(con, "d2", d2)
fit_names <- function(fit) sort(names(fit))
f <- lm_xtx(yna ~ x + f, d2, weights = w, offset = z, na.action = na.exclude)
expect_inherits(f$na.action, "exclude")
expect_identical(f$offset_call, quote(z))
expect_identical(f$env, environment())
expect_null(f$method)
expect_identical(names(f$data), c("design", "y", "weights", "offset"))
## the frame is not kept: model.frame() builds it again, as lm()'s
expect_null(f$model)
expect_equal(model.frame(f), model.frame(lm(yna ~ x + f, d2, weights = w, offset = z, na.action = na.exclude)))
f <- lm_xtx(yna ~ x + f, d2, weights = w, offset = z, na.action = na.exclude, model = FALSE)
expect_null(f$data)
expect_null(f$model)
f <- lm_xtx(yna ~ x + f, con, table = "d2", weights = w, offset = z)
expect_null(f$na.action)
expect_identical(f$offset_call, quote(z))
expect_null(f$method)
expect_identical(names(f$data), c("design", "y", "weights", "offset"))
expect_inherits(f$data$design, "xtx_remote")
expect_identical(f$rows, 39)

f <- glm_xtx(k ~ x + f, poisson, d2, weights = w, offset = log(z), na.action = na.exclude)
expect_inherits(f$na.action, "exclude")
expect_identical(f$offset_call, quote(log(z)))
expect_identical(f$formula, k ~ x + f)
f <- glm_xtx(k ~ x + f, poisson, d2, model = FALSE)
expect_null(f$data)
expect_null(f$model)
f <- glm_xtx(k ~ x + f, poisson, con, table = "d2", weights = w, offset = log(z))
expect_null(f$na.action)
expect_identical(f$offset_call, quote(log(z)))
expect_identical(f$formula, k ~ x + f)
## the classes of a fit: its kind, then "xtx_fit" (on which the methods
## dispatch)
expect_identical(class(lm_xtx(yna ~ x, d2)), c("xtx_lm", "xtx_fit"))
expect_identical(class(glm_xtx(k ~ x, poisson, d2)), c("xtx_glm", "xtx_fit"))

# fit$env: the formula's environment on every path; the arguments are
# evaluated there (and in the data), as model.frame() does
mkf <- function(fo) {
    wloc <- d$w
    sc <- 3
    force(fo)
    environment(fo) <- environment()
    fo
}
fo_lm <- mkf(y ~ x)
fo_glm <- mkf(k ~ x)
expect_identical(lm_xtx(fo_lm, d)$env, environment(fo_lm))
expect_identical(lm_xtx(fo_lm, con, table = "d")$env, environment(fo_lm))
expect_identical(glm_xtx(fo_glm, poisson, d)$env, environment(fo_glm))
expect_identical(glm_xtx(fo_glm, poisson, con, table = "d")$env, environment(fo_glm))
fw_m <- lm_xtx(fo_lm, d, weights = wloc * 2)
expect_equal(coef(fw_m), coef(lm(y ~ x, d, weights = w)))
## (remotely, a number of the formula's environment combines with columns;
## a local vector does not: "Remote columns combine only with numbers and
## other remote columns.")
fw_r <- lm_xtx(fo_lm, con, table = "d", weights = w * sc)
expect_equal(coef(fw_r), coef(lm(y ~ x, d, weights = w)))

# A design matrix as first argument: the same checks, in the same order
# (checks.R), for lm and glm; a remote design is not fitted directly
D <- design_matrix(y ~ x, d)
expect_error(lm_xtx(D, y = d$y, tol = -1), "tol")
Dr <- design_matrix(y ~ x, con, table = "d")
remote_design <- "A remote design is not fitted directly: give a formula and the remote data, as in lm_xtx(y ~ x, con, table = \"t\")."
expect_error(lm_xtx(Dr), remote_design, fixed = TRUE)
expect_error(lm_xtx(Dr, y = "y", weights = wneg), remote_design, fixed = TRUE)
expect_error(glm_xtx(Dr, binomial, y = "b1"), remote_design, fixed = TRUE)
