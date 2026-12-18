#!/usr/bin/env bash
# Phase 10, Parts E and F (our regime). Finished points are skipped.
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase10
run() { nice "$PY" -W ignore promatch_study/pm_soft.py --workers "$W" "$@" 2>&1 | tee -a logs/phase10/soft.log; }
run -d 11 -p 0.001 --minutes 25
run -d 9 -p 0.001 --minutes 25
run -d 13 -p 0.001 --minutes 15
run -d 11 -p 0.0005 --minutes 10
