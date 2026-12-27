# Reusing moments across factor combinations

[Code](benchmark-cells.R) and [results](benchmark-cells.csv) compare
`control = list(cells = FALSE)` with the default in `optimize_xtx()`.
Both runs use weighted PCG for least squares and weighted Newton-CG for
logistic regression, with tolerance 1e-6. Each timing includes setup
on an already built design. These are medians of seven interleaved runs
on one logical CPU, with one BLAS and XtX thread, on a shared host.

| Formula | Columns | Gaussian ms, rows → cells | CG steps | Logit ms, rows → cells | CG steps |
| --- | ---: | ---: | ---: | ---: | ---: |
| `~ g + h` | 49 | 22.2 → 16.3 | 5 → 5 | 41.2 → 34.4 | 6 → 6 |
| `~ x*(g+h)` | 98 | 58.6 → 16.9 | 16 → 6 | 119.0 → 47.9 | 22 → 8 |
| `~ g*h` | 600 | 189.6 → 13.4 | 35 → 1 | 411.7 → 42.1 | 54 → 3 |
| `~ x*g*h` | 1,200 | 2,568.7 → 16.7 | 224 → 1 | 4,189.2 → 45.7 | 376 → 4 |

All 600 combinations of two factors occur among 120,000 rows. A slope
varies continuously within each combination. Weighted counts and first
and second moments of the covariate suffice for repeated Gram products.
The full factorial models also allow independent solves per combination
followed by a change of basis. This explains the especially large gains
in the final two rows. Missing combinations, ridge penalties and more
general formulas can prevent that exact inverse. The largest absolute
coefficient change was 7.88e-8. All final maximum absolute score
components were below 1e-6.

The [native loss timings](benchmark-row-kernel.csv) separately compare
logit evaluation with an R callback on 100,000 rows. See the
[script](benchmark-row-kernel.R) for the requested derivatives.
