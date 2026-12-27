#!/usr/bin/env bash
# Run from a Linux desktop with a systemd user session and cgroup v2.
# R_LIBS must include dbreg HEAD, XtX, xtx.fit, DBI, duckdb and arrow.
set -eu
scripts=$(cd "$(dirname "$0")" && pwd)
root=$(mktemp -d)
echo "Logs, data and results in $root"
cd "$root"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ARROW_NUM_THREADS=1
export MALLOC_ARENA_MAX=2 MALLOC_MMAP_THRESHOLD_=131072
Rscript "$scripts/data.R"
mkdir candidate push pushdeep olddeep
ln -s ../*.parquet candidate/
ln -s ../wide.parquet push/
ln -s ../deep/wide.parquet pushdeep/
ln -s ../deep/wide.parquet olddeep/
run() (
    cd "$1"
    cap=768M
    case "$1" in *deep) cap=1536M;; esac
    threads=()
    if [[ -n "${CPU:-}" ]]; then threads=(taskset -c "$CPU"); fi
    systemd-run --quiet --user --scope -p MemoryMax="$cap" -p MemorySwapMax=0 \
        "${threads[@]}" Rscript "$scripts/fit.R" "$2" "$3" "$4" >"$2-$3.log" 2>&1
)
for test in logit repeated; do
    for method in auto moments; do run . "$test" "$method" 3; done
    for method in sql stream adaptive; do
        run candidate "$test" "$method" 3
        if [[ -n "${OLD_LIB:-}" ]]; then R_LIBS="$OLD_LIB:${R_LIBS:-}" run . "$test" "$method" 3; fi
    done
done
for method in auto moments; do run . wide "$method" 1; run deep wide "$method" 1; done
for method in sql arrow; do run candidate wide "$method" 1; run deep wide "$method" 1; done
if [[ -n "${OLD_LIB:-}" ]]; then
    R_LIBS="$OLD_LIB:${R_LIBS:-}" run . wide arrow 1
    R_LIBS="$OLD_LIB:${R_LIBS:-}" run . wide sql 1
    R_LIBS="$OLD_LIB:${R_LIBS:-}" run olddeep wide arrow 1
fi
run push wide stream 1
run pushdeep wide stream 1
Rscript "$scripts/summarize.R"
