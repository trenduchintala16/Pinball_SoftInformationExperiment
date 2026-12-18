#!/usr/bin/env bash
# Phase 10, K1 and Part B with Pinball (our regime). Finished points are skipped.
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase10
run() { nice "$PY" -W ignore promatch_study/pm_chain.py --workers "$W" "$@" 2>&1 | tee -a logs/phase10/chain.log; }
run -d 11 -p 0.001 --minutes 125
run -d 9 -p 0.001 --minutes 25
run -d 7 -p 0.001 --minutes 10
run -d 13 -p 0.001 --minutes 15
# d = 11 again on fresh shots: the first run stopped at its deadline with 183 MWPM errors, below the 200
# needed for error-rate comparisons; summarize.py merges the two runs
run -d 11 -p 0.001 --minutes 30 --tag b
