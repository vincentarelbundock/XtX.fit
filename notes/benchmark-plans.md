# Reusable design operations

The [benchmark script](benchmark-plans.R) uses 100,000 observations and
reports median milliseconds over nine runs. Designs are built before
timing. All comparisons check the numerical outputs first.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript notes/benchmark-plans.R notes/benchmark-plans.csv
Rscript notes/benchmark-plans.R notes/benchmark-plans-fits.csv fits
```

## What was measured

The [operation timings](benchmark-plans.csv) compare separate calls and a
reused execution plan in randomized order. The ratio is separate time
divided by planned time. Values above one favor the plan.

- **Prepare** compares the same gradient and diagonal callback on a raw
  design and on a plan. It measures repeated validation and setup.
- **Evaluate** compares conventional R products with a tiled R callback
  computing the same gradient and diagonal. The callback incurs R dispatch
  and row indexing on every tile.
- **Products** combines three transpose products and a weighted diagonal.
- **Scores** adds 60 groups of scores using the first right hand side.
- **10 products** compares a diagonal and ten weighted Gram products with
  creating one operator and applying it ten times. Operator setup and
  preconditioner construction are included.

The four designs are a numeric matrix with 30 columns, a factor with
100 levels, its interaction with a continuous covariate, and that
interaction plus a second factor with 60 levels. The dense input is
a plain double matrix. The other three are structured XtX designs.

## Whole fits

The [previous](benchmark-plans-before.csv) and [current](benchmark-plans-fits.csv)
runs use the same script in separate R sessions with the previous local
XtX 0.0.1.3 and current 0.0.1.4 builds and their corresponding xtx.fit
working trees. Both use weighted ridge logistic regression with a
Newton-CG gradient tolerance of 1e-6. Each fit includes plan and operator
construction. Each is checked against the direct reducer with a tighter
deviance tolerance of 1e-11. The reducer computes covariance as well.
The two solvers use different stopping rules. Small timing differences
across sessions can reflect machine load.

### Results on this machine

| Design | Columns | Previous Newton-CG (ms) | Planned Newton-CG (ms) | Current direct reducer (ms) |
| --- | ---: | ---: | ---: | ---: |
| Dense | 30 | 68.83 | 51.06 | 35.23 |
| Factor | 100 | 22.20 | 21.37 | 9.26 |
| Slopes | 200 | 32.81 | 25.89 | 15.03 |
| Mixed | 259 | 51.25 | 50.07 | 31.15 |

The direct reducer was fastest on these four modest-width problems.
Newton-CG took four inner iterations in total on the slopes design,
down from ten. The other designs took the same number as before.

For ten matrix-free products the factor and slopes cases improved by
8.45x and 6.59x. The mixed design improved by only 1.05x. Its second
factor introduces cross-block terms that still require access to the
rows. Combining grouped scores with the other products saved time on
every design. Without grouped scores the combined three-column transpose
and diagonal were faster on dense input but slower on each of the
structured designs. The R callback also lost to individual products on
those structured designs. Use a specialized product when that is all
the computation needs.

## Wide factor interactions

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript notes/benchmark-wide-operator.R notes/benchmark-wide-operator.csv
```

The [wide experiment](benchmark-wide-operator.R) includes the execution
plan and operator in each of seven timed fits on the same prebuilt design.
It uses 10,000 levels with 20 observations per level and a continuous
predictor. Each level has its own intercept and slope. All coefficients
receive a unit ridge penalty. The dense design would require 32 GB and
the full double Gram 3.2 GB, excluding other allocations. These are
calculated sizes, not measurements of peak memory. Both versions use
matrix-free products. The script independently checks the maximum
absolute penalized gradient using ordinary design products.

| Fit | Previous (ms) | Current (ms) | Speedup | Total CG iterations |
| --- | ---: | ---: | ---: | ---: |
| Least squares | 93.42 | 25.18 | 3.71x | 24 to 1 |
| Logistic | 296.20 | 91.82 | 3.23x | 23 to 5 |

The [previous run](benchmark-wide-before.csv) and [current run](benchmark-wide-operator.csv)
used identical inputs in separate single-threaded R sessions after package
checks completed. Both had one outer iteration for least squares and five
for logistic regression. The current maximum absolute gradients were
below 7e-10. Matching factor and slope blocks permit a joint 2 by 2
Schur complement. The result is one inner iteration per outer step on
this design. Overlapping factors or ill-conditioned blocks may need more.
