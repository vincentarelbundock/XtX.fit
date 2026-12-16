# xtx.fit

`xtx.fit` fits linear models (`lm_xtx()`) and generalized linear models
(`glm_xtx()`) on the design matrices of
[XtX](https://github.com/vincentarelbundock/XtX), without forming the dense
model matrix. Results match `lm()` and `glm()` up to rounding. The same code
fits data frames, `XtX` design matrices and remote data (DuckDB tables,
Parquet files).

The package exports `lm_xtx()` and `glm_xtx()`. It reaches `XtX` only
through its exported functions: `design_matrix()`, `design_matrices()`, the base R methods of
designs and columns (products, `qr()`, `with()`, row subsets) and
`design_statistic()`.

## Installation

```r
remotes::install_github("vincentarelbundock/XtX/r")
remotes::install_github("vincentarelbundock/XtX.fit")
```

## Example

In memory:

```r
library(xtx.fit)
set.seed(1)
d <- data.frame(x = rnorm(1000), f = factor(sample(letters[1:5], 1000, TRUE)))
d$y <- d$x + as.integer(d$f) + rnorm(1000)
d$k <- rpois(1000, exp(0.3 * d$x))

fit <- lm_xtx(y ~ x * f, d)
all.equal(coef(fit), coef(lm(y ~ x * f, d)))
summary(fit)

glm_xtx(k ~ x + f, poisson, d)
```

On a DuckDB table (the data stay in the database):

```r
con <- DBI::dbConnect(duckdb::duckdb())
DBI::dbWriteTable(con, "d", d)
fit <- lm_xtx(y ~ x * f, con, table = "d")
all.equal(coef(fit), coef(lm(y ~ x * f, d)))
p <- predict(glm_xtx(k ~ x + f, poisson, con, table = "d"), type = "response")
head(as.vector(p))
DBI::dbDisconnect(con)
```

See `?lm_xtx`, `?glm_xtx` and `?remote_fits`.
