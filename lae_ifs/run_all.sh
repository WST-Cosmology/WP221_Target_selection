#!/bin/bash
# Recompute all the results (about 15 min, 6 GB of memory). Run after download_data.sh.
# The runs are sequential on purpose: each one already uses 6 threads and about 6 GB.
set -e
cd "$(dirname "$0")/scripts"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="${PYTHON:-python}"
$PY blind_search.py deep
for t in 0.25 1 4; do for s in 1 2 3 4 5; do $PY blind_search.py $t $s; done; done
for t in 0.25 1 4; do for s in 1 2 3 4; do $PY inject.py $t $s; done; done
$PY summary.py
$PY deep_recovery.py
$PY inject_summary.py 0.25 1 4
$PY plot_summary.py
$PY density_mmax.py
