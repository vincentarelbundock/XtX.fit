# Comparing Cholesky IRLS fits

Run from the xtx.fit repository with both local R packages installed, XtX first.
The measured run used R 4.5.3, XtX 0.0.1.5, xtx.fit 0.0.1 and fastglm
0.1.6 (commit [9c68069](https://github.com/jaredhuling/fastglm/tree/9c6806963cce53f807e44d1486ab9989b36633b6))
on Linux x86-64. The script also prints session information.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 XTX_REPS=3 XTX_LARGE=true \
  taskset -c 4 Rscript notes/benchmark-reducer.R notes/benchmark-reducer.csv
```

The [results](benchmark-reducer.csv) give median milliseconds. The ratio is fastglm time divided by
xtx.fit time. Three repetitions give an indication of performance on this
machine. Small differences can change sign between runs.

## What is matched

Both solvers use unpenalized Cholesky IRLS with zero starting coefficients,
relative tolerance 1e-10, at most 100 iterations and full covariance. Each
fit uses one thread. The reducer solves for an increment via the score
and information. For these canonical links this is algebraically equivalent
to solving the weighted least-squares problem for the next coefficients.
The script checks convergence, coefficients, covariance, deviance, iteration
counts and, for streams, pass counts before timing. The test cases take full
steps. The two implementations can behave differently near a boundary or on
rank-deficient data.

In fastglm, the [covariance option](https://github.com/jaredhuling/fastglm/blob/9c6806963cce53f807e44d1486ab9989b36633b6/R/validation.R#L290-L296)
selects a stopping rule. We use `covariance = "previous"` to require a
small Fisher decrement and a small deviance change on the final step.
The [in-memory loop](https://github.com/jaredhuling/fastglm/blob/9c6806963cce53f807e44d1486ab9989b36633b6/inst/include/glm_base.h#L223-L331)
and [streaming loop](https://github.com/jaredhuling/fastglm/blob/9c6806963cce53f807e44d1486ab9989b36633b6/src/fit_streaming_glm.cpp#L1254-L1317)
differ on whether the first step can establish convergence. The reducer
follows that distinction. The [sparse solver](https://github.com/jaredhuling/fastglm/blob/9c6806963cce53f807e44d1486ab9989b36633b6/inst/include/glm_sparse.h#L582-L600)
recomputes the information at the estimate, so those rows use
`control = list(information = "estimate")` in xtx.fit.

## What is timed

- In memory, both designs are prepared before timing. fastglm uses a dense
  matrix for numeric inputs and a sparse matrix for factor interactions.
  The focused case uses the README design with no intercept.
- For streaming, both use the same indexed Parquet reader with 100,000 rows
  per file. Each timed run includes reads and design construction. XtX uses
  its reusable plan and fastglm receives a dense model matrix for each
  batch. The streaming comparison includes that representation cost.
  This measures the replayable reader interface, separate from automatic
  Arrow batching on a remote XtX design.
- These are optimizer results. The default formula fits, a full statistical
  summary, and matrix-free solvers are outside these timings.

The reducer validates each batch during its initial evaluation. For these
four-step Parquet fits it reads each file five times. fastglm reads it six
times, including a validation pass. The script checks both counts.
The operating system's file cache was left enabled.

## Matched results

All eleven cases passed the checks. The largest absolute differences
were below 4.24e-13 for coefficients and 5.87e-16 for covariance entries.

| Input | Rows | Columns | Family | xtx.fit ms | fastglm LLT ms | Ratio |
|---|---:|---:|---|---:|---:|---:|
| Focused | 10,000 | 100 | Logit | 21.48 | 36.36 | 1.69 |
| Numeric | 50,000 | 30 | Logit | 19.89 | 30.78 | 1.55 |
| Numeric | 100,000 | 30 | Logit | 37.58 | 60.85 | 1.62 |
| Numeric | 100,000 | 30 | Poisson | 40.03 | 70.74 | 1.77 |
| Numeric | 100,000 | 30 | Gaussian | 13.27 | 20.95 | 1.58 |
| Factor slopes | 50,000 | 200 | Logit | 9.02 | 14.53 | 1.61 |
| Factor slopes | 100,000 | 100 | Logit | 17.00 | 30.36 | 1.79 |
| Numeric | 1,000,000 | 10 | Logit | 183.27 | 303.10 | 1.65 |
| Factor slopes | 1,000,000 | 100 | Logit | 136.73 | 348.93 | 2.55 |
| Numeric (Parquet) | 1,000,000 | 10 | Logit | 1103.03 | 2077.41 | 1.88 |
| Factor slopes (Parquet) | 1,000,000 | 100 | Logit | 865.35 | 8225.82 | 9.51 |

The Gaussian reducer can reuse constant curvature. For logistic and
Poisson fits in memory, the final Gram can be deferred when inference
uses the previous factor. Streaming fits accumulate the Gram while
the batch is available to avoid an extra read.

The [compression benchmark](benchmark-compression.R) compares adaptive compression
with compression disabled. The [archived measurements](benchmark-compression.csv)
also include an experimental prefix probe. See the
[discussion of passes and unique rows](benchmark-dbreg/README.md#separate-in-process-stream-benchmarks).
The [multi-factor CG comparison](benchmark-cells.md) measures a different
optimizer against its own row-based implementation.
