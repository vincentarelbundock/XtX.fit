# Pairwise Gram products and block elimination

Each entry is the median of seven interleaved weighted least-squares fits
on 100,000 rows using one thread pinned to CPU 4. Timing starts with a
compiled design and includes operator preparation and PCG. All three runs
use the same solver and convergence criteria.

| Design | Columns | Automatic storage | Rows (ms) | Automatic (ms) | Schur (ms) | CG iterations, rows / automatic / Schur |
|---|---:|---|---:|---:|---:|---:|
| Repeated pairs | 298 | pairs | 17.9 | 16.3 | 19.3 | 7 / 7 / 11 |
| Diffuse pairs | 1,198 | rows | 18.8 | 20.0 | 44.8 | 8 / 8 / 14 |
| Varying slopes | 476 | pairs | 35.5 | 22.4 | 30.1 | 9 / 9 / 18 |
| Mostly unique pairs | 14,998 | rows | 41.4 | 43.5 | 171.1 | 16 / 16 / 27 |
| Weak mobility | 898 | rows | 68.8 | 69.3 | 35.2 | 46 / 46 / 22 |

The rows baseline disables multi-factor grouping with `cells = FALSE`.
Automatic storage first checks whether joint cells reduce term visits.
For additive factors it can then compare an upper bound on pairwise
products with row work. This search costs time even when it selects rows.
For varying slopes, pairwise storage saved 37% at the same iteration count.

The Schur column records the retired `preconditioner = "schur"` path.
It eliminated the largest additive factor block. The automatic solver
can separately use a Schur complement within its block preconditioner.
That calculation remains enabled in the automatic column.

The experimental solver started with
implicit products and could form the reduced matrix once estimated savings
across previous right-hand sides cover construction. These operation
counts estimate work and provide no guarantee on peak memory or runtime.

In the weak mobility design two factors agree except where 3% of rows
were resampled. Schur was 1.97 times as fast as automatic PCG there.
On the mostly unique design it took 3.94 times as long. We removed the explicit solver after it lost four of five comparisons. Across all runs the largest absolute
coefficient difference from automatic PCG was 1.06e-7 and the largest
absolute entry of the weighted normal-equation residual was 4.21e-7.

The [script](benchmark-pairs.R) now compares rows and automatic storage.
The [archived measurements](benchmark-pairs.csv) include explicit elimination.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 Rscript notes/benchmark-pairs.R results.csv
```
