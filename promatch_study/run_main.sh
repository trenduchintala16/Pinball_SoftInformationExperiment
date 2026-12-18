#!/usr/bin/env bash
# Phase 10 main pass: every point, one after the other (each uses all workers). Finished points are skipped.
set -uo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase10
run() { nice "$PY" -W ignore promatch_study/pm_run.py --workers "$W" "$@" 2>&1 | tee -a logs/phase10/main.log; }
# paper regime, p = 1e-4: gate A4 by direct sampling (no logical errors can be seen here)
run --regime paper -d 11 -p 0.0001 --minutes 6
run --regime paper -d 13 -p 0.0001 --minutes 4
# our regime: until MWPM has 1,000 logical errors or the deadline
run --regime our -d 11 -p 0.001 --minutes 25
run --regime our -d 13 -p 0.001 --minutes 25
run --regime our -d 9 -p 0.001 --minutes 25
run --regime our -d 9 -p 0.0005 --minutes 25
run --regime our -d 7 -p 0.001 --minutes 25
run --regime our -d 7 -p 0.0005 --minutes 25
run --regime our -d 7 -p 0.0003 --minutes 15
run --regime our -d 11 -p 0.0005 --minutes 12
run --regime our -d 9 -p 0.0003 --minutes 25
run --regime our -d 11 -p 0.0003 --minutes 5
# paper regime, operational numbers (MWPM cannot reach 200 errors at these points)
run --regime paper -d 11 -p 0.0005 --minutes 5
run --regime paper -d 13 -p 0.0005 --minutes 5
run --regime paper -d 11 -p 0.0003 --minutes 2
run --regime paper -d 13 -p 0.0003 --minutes 2
