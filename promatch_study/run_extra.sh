#!/usr/bin/env bash
# Phase 10 supplementary pass (see pm_extra.py). Finished points are skipped.
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase10
run() { nice "$PY" -W ignore promatch_study/pm_extra.py --workers "$W" "$@" 2>&1 | tee -a logs/phase10/extra.log; }
run --regime our -d 11 -p 0.001 --minutes 5
run --regime our -d 9 -p 0.001 --minutes 4
run --regime our -d 13 -p 0.001 --minutes 5
run --regime our -d 7 -p 0.001 --minutes 3
run --regime our -d 11 -p 0.0005 --minutes 4
run --regime our -d 9 -p 0.0005 --minutes 4
run --regime paper -d 11 -p 0.0005 --minutes 2
run --regime paper -d 13 -p 0.0005 --minutes 2
