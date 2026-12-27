# Parquet regression under hard memory limits

[dbreg 3b56ba2](https://github.com/grantmcdermott/dbreg/tree/3b56ba2807e137807856b57388b0b3637ac340f5)
was the GitHub HEAD checked on 2026-12-26. The previous and current local
builds used XtX 0.0.1.4 and 0.0.1.5 respectively, with matching xtx.fit
trees. Pushdown denotes the integrated SQL moments path.
See [results](results.csv) and [individual fits](samples.csv).

## Wide OLS

Each fit used 29 predictors, an intercept and one continuous response.
The 888 MB and 1,728 MB files each exceeded the **entire fit process**
memory limit. Linux cgroup v2 enforced 768 and 1,536 MiB respectively
with swap disabled. These limits simulate smaller machines on a larger
host. The operating system file cache was warm. Direct Arrow used
`mmap=FALSE` so shared file mappings could not inflate its measured RSS.

| Method | 3.7M rows, seconds | Peak MiB | 7.2M rows, seconds | Peak MiB |
| --- | ---: | ---: | ---: | ---: |
| dbreg auto | 10.16 | 343 | 18.79 | 345 |
| dbreg moments | 6.74 | 342 | 11.60 | 344 |
| lm_xtx default SQL | 7.72 | 330 | 15.60 | 341 |
| lm_xtx reducer with SQL moments | 6.03 | 334 | 10.85 | 336 |
| Direct Arrow, previous reducer | 4.88 | 556 | 10.10 | 568 |
| Direct Arrow, current reducer | 2.32 | 516 | 4.01 | 526 |

The direct reader uses a `design_matrix()` reader over individual Parquet row
groups and verifies the actual number of reads. The previous reducer
needed three passes, the current one needed one. dbreg auto selected
moments, with approximately two full-file reads versus one when
explicitly requesting moments. Pushdown uses one main SQL pass plus
small setup reads. Each wide timing is a single run. Treat close differences
cautiously. The DuckDB record-batch reducer before pushdown exceeded the
hard limit on both files, including with compression disabled. The table
only lists completed fits. Historical OOM trials are excluded from the
rerun script.

## Logistic regression

The input has 1M rows and three numeric predictors. Times are medians
of three fits in milliseconds under the 768 MiB cap.

| Design | dbreg auto | dbreg moments | Default SQL | Reducer | Adaptive reducer |
| --- | ---: | ---: | ---: | ---: | ---: |
| Continuous | 1,119 | 1,007 | 5,928 | 1,102 | 1,400 |
| 100 patterns | 1,075 | 1,110 | 5,404 | 1,123 | 326 |

The SQL projection change reduced peak RSS from 497 to 367 MiB on
continuous data but increased logged Parquet reads from 6.17 to 15.26
file equivalents. Adaptive compression cut objective passes from four
to one on repeated inputs, with overhead for unique rows. The default
SQL fits completed under these settings. This did not reproduce the
earlier side experiment's OOM on a different dataset.

## Reproduction and interpretation

Install the packages above plus DBI, duckdb 2.0.0, and arrow. With
the current libraries on the R search path, run `bash run.sh` in a
Linux systemd user session. Set `OLD_LIB` to a previous R library for
historical comparisons and optionally `CPU` to pin to one available CPU.
The script creates a temporary directory for about 3 GB of synthetic
data and outputs. It runs sequentially. The recorded fits ran pinned
to individual CPUs with some concurrent work on other CPUs.
DuckDB's 128 MB setting and single thread were verified via SQL.
BLAS, OpenMP, Arrow and XtX also used one thread.

Timings include fitting and coefficient and covariance extraction,
excluding startup, view registration and input generation. RSS is the
process high-water mark including package load, in MiB. The `stream`
method under source `pushdown` is the SQL reducer invoked with
compression disabled. `arrow` is the direct row-group reader.
`file_equiv` divides DuckDB FileSystem READ bytes by file size. It
includes partial-column and metadata reads, not physical disk traffic.
`passes` counts reported reducer passes over the original source.

All comparisons use dbreg moments as the reference, removing its
binomial IID multiplier (n-1)/(n-p) before covariance comparison.
Maximum absolute coefficient differences were 5.8e-14 for OLS and
3.1e-9 for logistic regression. Maximum absolute covariance differences
were below 8e-20 and 3.8e-10 respectively. The packages retain their
own stopping rules and information evaluation points.

## Why the default GLM still uses SQL

In a separate [storage test](../benchmark-remote-storage.R), the original
remote GLM ran out of DuckDB memory on 1M rows with 29 predictors.
It retained successive full-size temporary tables. The updated loop
names working columns in lazy SQL projections. Each projection applies
the design filter and uses `OFFSET 0` to limit repeated expression
expansion by DuckDB. The new loop completed with zero temporary tables
and no spill under a 128 MB DuckDB limit, in 5.97 s for three predictors
and 52.13 s for 29. These are single observations. The wide fit differed
from the reducer by at most 1.72e-10 in coefficients and 2.52e-9 in
covariance elements. This test limits DuckDB internally, unlike the
whole-process limits above.

The reducer supports a narrower set of full-rank likelihoods and returns
an optimizer result. Switching by default would change how aliased
coefficients, initial values, convergence, fitted values and inference
are handled. The default keeps that behavior and pays for more queries.

## Separate in-process stream benchmarks

On ten batches of 20,000 rows, the Gaussian reducer went from three
passes to one. Seven-run medians fell from 51.9 to 16.8 ms for three
predictors and 124.6 to 55.2 ms for 29. See the [script](../benchmark-gaussian.R),
[previous](../benchmark-gaussian-before.csv) and [current](../benchmark-gaussian.csv)
results. The reader slices a resident data frame, so disk I/O is excluded.

On a [logistic stream](../benchmark-compression.R) with 400 patterns, both
compression modes reduced five passes to one and took about 30 ms
versus 114 ms with compression disabled. With unique rows, full
compression took 147 ms, probing 1,000 rows took 110 ms and disabling
compression took 124 ms. These are [nine-run medians](../benchmark-compression.csv).
We removed the probe because a unique prefix cannot rule out later duplicates.
