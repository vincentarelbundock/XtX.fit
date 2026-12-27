# One Gram operator for varying coefficients

The same operator now handles intercepts, multiple slopes, products,
matrix-valued basis terms and shared covariates. It reads the compiled
design, including column order and factor coding. A group is an observed
combination of factor levels. The operator caches the group map and
numeric basis, then updates the weighted crossproducts when weights change.

For a complete factorial, differences between group coefficients and
the reference group can be converted to treatment contrasts by
inclusion-exclusion. The operator factors each local block and uses a
Schur complement for the shared coefficients. In well-conditioned
unpenalized models this preconditioner gives a solution in one CG step
per weighted linear system, up to rounding.

## Results

Weighted least squares, 120,000 rows, 30 × 20 levels. Times are medians
of seven full PCG fits on a prebuilt design in milliseconds. The earlier
version already optimized one varying slope. The last column measures
the new implementation on a separate binary response using Newton-CG.

| Formula | Columns | Previous ms | Current ms | CG steps, previous → current | Current logit ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| `~ g*x` | 60 | 11.42 | 13.15 | 1 → 1 | 48.53 |
| `~ (g+h)*x` | 98 | 17.09 | 16.20 | 6 → 6 | 54.93 |
| `~ g*h*x` | 1,200 | 16.69 | 17.54 | 1 → 1 | 57.99 |
| `~ g*h*(x+z)` | 1,800 | 5,375.06 | 19.51 | 368 → 1 | 81.75 |
| `~ g*h*poly(x,2)` | 1,800 | 1,783.72 | 19.86 | 156 → 1 | 68.85 |
| `~ g*h*(x+z)+s+t` | 1,802 | — | 22.79 | — → 1 | 84.23 |
| `~ g*h*splines::ns(x,3)+s` | 2,401 | — | 23.55 | — → 1 | 110.92 |

The two-slope and polynomial cases were about 275× and 90× faster.
The single-factor and one-slope crossed fits took 1.73 and 0.85 ms
longer. All timed cases converged with maximum absolute weighted
score below 1e-6. These benchmarks use separate runs on one pinned
logical CPU on a shared host. Other package checks were active during
the logistic run. Treat small timing differences cautiously.

## Limits

Missing combinations, singular local or shared blocks, partial
interactions and penalties that couple treatment contrasts can require
simpler preconditioning. The product still applies the original penalty
in coefficient space. Additive factors use marginal block corrections.
The plan needs an intercept, treatment-coded factor main effects and
a common term for each varying basis. Group storage grows quadratically
with basis width. The current planner compares estimated operation counts for
joint cells, [pairwise products](benchmark-pairs.md) and rows.

## Reproduction

The [benchmark](benchmark-basis.R) uses one XtX thread. Run from the
xtx.fit repository with the desired versions of both packages installed.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript notes/benchmark-basis.R current.csv
FAMILY=logit Rscript notes/benchmark-basis.R logit.csv
# In the earlier library with the scalar-slope implementation
Rscript notes/benchmark-basis.R before.csv single additive crossed slopes polynomial
```

See [previous Gaussian](benchmark-basis-before.csv),
[current Gaussian](benchmark-basis.csv) and [current logistic](benchmark-basis-logit.csv)
for exact scores and iterations.
