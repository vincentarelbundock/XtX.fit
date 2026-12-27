# xtx.fit

`xtx.fit` fits linear models (`lm_xtx()`) and generalized linear models
(`glm_xtx()`) on the design matrices of
[XtX](https://github.com/vincentarelbundock/XtX), without forming the dense
model matrix. Results match `lm()` and `glm()` up to rounding. The same code
fits data frames, `XtX` design matrices and remote data (DuckDB tables,
Parquet files).

The package also exports `optimize_xtx()` for coefficient estimation with
custom losses and penalties. It uses XtX's public design and row
kernel APIs. Install XtX 0.0.1.6 or later
before building xtx.fit.

## Installation

For local sibling checkouts, run the following from the xtx.fit directory.

```sh
R CMD INSTALL ../XtX/r
R CMD INSTALL .
```

Once both repositories contain the updated packages, you can install from GitHub.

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

## Iterative optimization

For coefficient estimates on an in-memory design, `optimize_xtx()` can
avoid both the dense design and the square matrix of crossproducts.
For structured designs, automatic selection uses preconditioned conjugate
gradients for least squares and Newton-CG for logistic and Poisson
regression. For a dense numeric matrix with at least as many rows as
columns, it compares the estimated work of a direct solve with the work
allowed by the CG iteration limit. The optimizer reuses an XtX execution plan across iterations and
builds a weighted Gram operator for each inner solve. For treatment-coded
factors, XtX groups rows by observed level combinations. Each group
uses the same calculation for intercepts, multiple slopes, numeric
interactions, polynomial terms and splines. For example,
`~ g*h*(x+z) + s` fits a different intercept and two slopes per
combination of `g` and `h`, with a common coefficient on `s`.

Complete unpenalized factorials with well-conditioned blocks can use
an exact inverse inside CG. XtX solves for shared coefficients using a
Schur complement. Additive models use separate corrections for each
factor. The product still accounts for all columns and any penalty.
Unsupported or expensive layouts fall back to row products.
Set `control = list(cells = FALSE)` to disable grouping across factors.
For additive factors, XtX can store sparse pairwise crossproducts when
joint combinations are too numerous.
See the [basis benchmarks](notes/benchmark-basis.md) and
[pairwise benchmarks](notes/benchmark-pairs.md).

```r
X <- XtX::design_matrix(~ x * f, d)
fit <- optimize_xtx(X, d$k, poisson())
stopifnot(fit$converged)
coef(fit)

# Elastic net on the sum of losses, leaving the intercept unpenalized
fit <- lm_xtx(y ~ x * f, d, optimizer = list(
    penalty = list(lambda = 1, alpha = 0.5)
))

# Custom derivatives are with respect to the linear predictor
squared <- list(
    loss = function(y, eta) (eta - y)^2 / 2,
    gradient = function(y, eta) eta - y
)
fit <- optimize_xtx(X, d$y, squared)
```

Check `fit$converged`, `fit$error` and `fit$message` before using the
estimates. The optional `optimizer` argument to `lm_xtx()` and `glm_xtx()`
returns the same compact optimization result. Omit it for standard
model summaries, alias detection and the existing SQL fitting path.

See `?optimize_xtx` for Huber and quantile regression, penalty options,
custom objectives and stopping rules.

## One fitting loop for in-memory designs and batches

Use `optimizer = "reduce"` for full-rank Gaussian identity, binomial logit
or Poisson log models. The reducer solves a Cholesky system per step and
retains a square information matrix. Use the matrix-free methods above
when this matrix would be too large.

```r
fit <- glm_xtx(k ~ x * f, poisson, d, optimizer = "reduce")
stopifnot(fit$converged)
vcov(fit)

# Each read must reproduce the same batch, with consistent factor levels.
read_batch <- function(i) d[(100 * i - 99):(100 * i), ]
src <- XtX::design_matrix(~ x * f, read_batch, n_chunks = 10, prototype = d)
streamed <- optimize_xtx(src, "k", poisson(), method = "reduce")
all.equal(coef(fit), coef(streamed))
```

With an XtX version supporting Arrow datasets, you can also use the
arrow package directly. Supply a prototype with the column types and
all factor levels needed across batches. Arrow may read ahead.

```r
src <- design_matrix(~ x, arrow::open_dataset("data.parquet"),
                     prototype = data.frame(x = numeric(), y = numeric()))
fit <- optimize_xtx(src, "y", method = "reduce")
```

For DuckDB tables or Parquet paths, use `optimizer = "reduce"` with the
usual formula interface. For lower memory use during batch reads, install
nanoarrow with duckdb 1.5.6 or newer. XtX uses this combination automatically
when supported. Otherwise install arrow. The fallback can buffer the
entire query result. `chunk_size` controls rows per batch, not peak memory.
Use row-local transformations and an unchanged
source across passes. Each pass fetches the predictors, response, weights
and offset together. Batched fits keep no observation-length output.
The initial pass validates the data and evaluates the starting coefficients.
`fit$passes` counts objective passes over the source. `fit$evaluations`
counts all trials including those on compressed rows.

Gaussian identity fits on streams and remote sources normally compute
crossproducts, the response sum of squares and row counts in one pass.
For an unscaled SQL design with a database response, no weights and no
offset, the database computes those quantities. Poor conditioning or
near cancellation in the residual sum of squares triggers a QR replay.

The default remote GLM retains the initialization, alias handling and
inference of the original fitting loop. Use `optimizer = "reduce"`
explicitly for the supported full-rank models.

### Repeated rows

For streamed and remote binomial logit and Poisson log fits, the reducer groups
identical model inputs and offsets during the initial pass. On success,
subsequent steps work on the groups without reading the source again.
Grouping preserves prior weights and binomial trial counts. Streamed
Gaussian fits always use moments. In memory, grouping also supports
Gaussian fits and preserves within-group variation. Request it with
`control = list(compress = TRUE)`.

```r
grouped <- optimize_xtx(src, "k", poisson(), method = "reduce",
                        control = list(compress = TRUE))
grouped[c("compressed", "patterns", "compression_reason", "passes", "evaluations")]
```

The default limits are one million patterns and 256 MiB for the native
table. Representative rows, temporary buffers and the input batch use
additional memory. If a limit is exceeded, the initial evaluation
still counts and fitting continues on the original source.
Unique rows incur hashing overhead without saving reads. For continuous
inputs expected to be unique, use `control = list(compress = FALSE)`.
The global option `xtx.remote_compress = FALSE` disables the default attempt.

The lower-level `XtX::design_reduce(..., compress = TRUE)` accepts additive statistics
for other uses. See [the compression benchmark](notes/benchmark-compression.R)
for a comparison with and without repeated rows.

### Tiled evaluation

For supported numeric and factor designs, XtX computes the predictor,
evaluates the loss and accumulates derivatives while
the same rows are in memory. A factor with group-specific intercepts and
slopes uses per-group sums. Each native worker has its own accumulator.
Use `options(xtx.threads = 2L)` to request two workers. A single-threaded
BLAS avoids competing thread pools.

Bind a native Gaussian, logit, Poisson or Huber kernel once. You can use it
on a predictor vector or pass it to a prepared design.

```r
D <- XtX::design_matrix(~ x * f, d)
K <- XtX::row_kernel(poisson(), d$k)
at_zero <- K(numeric(nrow(d)))
state <- XtX::design_eval(XtX::design_prepare(D), numeric(ncol(D)), K,
                          outputs = c("value", "gradient", "info"))
```

For custom row-wise calculations use `XtX::design_eval()` directly.
The callback below computes a Poisson loss and the requested derivatives.
The returned `gradient` and `info` are in coefficient space.

```r
D <- XtX::design_matrix(~ x * f, d)
loss <- function(eta, rows, order) {
    mu <- exp(eta)
    y <- d$k[rows]
    list(value = sum(mu - y * eta),
         gradient = if (order >= 1L) mu - y,
         hessian = if (order == 2L) mu)
}
XtX::design_eval(D, numeric(ncol(D)), loss)
```

R callbacks run serially. Custom `optimize_xtx()` objectives still see a
whole batch. In the reducer, set `constant_hessian = TRUE` in the objective
list only if the second derivatives are independent of the predictor.

Run `Rscript notes/benchmark-reducer.R results.csv` with single-threaded
BLAS for matched fastglm 0.1.6 LLT benchmarks. Set `XTX_LARGE=true` for
million-row cases including Parquet readers, and `XTX_REPS` to change the
number of repetitions. In-memory designs are built before timing. Both
streaming methods read the same files and build designs inside the timer.


### Reusing a design in other estimators

The same primitives are available directly from XtX. For the Poisson
example above, compute the gradient, diagonal of the information matrix,
per-row curvature and grouped scores without allocating the full Gram.

```r
plan <- XtX::design_prepare(D)
b <- numeric(ncol(D))
s <- XtX::design_eval(plan, b, loss, by = d$f,
    outputs = c("gradient", "diagonal", "curvature", "scores"))
A <- XtX::gram_operator(plan, s$curvature, ridge = 0.1)
direction <- A$precondition(-s$gradient)
A$mult(direction)
```

If the row quantities already exist, skip the callback. The first
right hand side supplies the score multiplier. Weights apply to the
Gram diagonal and leave both transpose products unchanged.

```r
XtX::design_eval(plan, rhs = cbind(1 - d$k, d$y), weights = s$curvature,
                     outputs = c("transpose", "diagonal", "scores"), by = d$f)
```

Plans retain the original rows. Prepare a new plan for different rows
and a new operator when weights change. See the
[execution plan benchmarks](notes/benchmark-plans.md) for timings and limits.
