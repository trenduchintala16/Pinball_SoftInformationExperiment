#!/usr/bin/env bash
# Phase 12 (does a cluster-growing, union-find decoder clear the accuracy bar?): reruns everything.
# Finished steps are skipped (delete the json under artifacts/phase12/<step>/ to redo one).
# About 4.5 hours on 46 cores, everything under nice.
#
#   ./run_phase12.sh            all steps (checks, gates, points, d = 15, summary)
#   ./run_phase12.sh runs       checks, gates and the four points only
#   ./run_phase12.sh d15        the optional d = 15 point only
#   ./run_phase12.sh summary    only results.json, tables, score and figures from the stored results
#
# artifacts/phase12/predictions.json was committed before any decoder code was written or run and is not
# touched here.
set -uo pipefail
cd "$(dirname "$0")"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase12 artifacts/phase12
STEP=${1:-all}
run() { nice "$PY" -W ignore "$@" 2>&1 | tee -a logs/phase12/run.log; }

if [ "$STEP" = all ] || [ "$STEP" = runs ]; then
  # -- self-checks: compiled decoder = literal step-by-step mesh model; pair tables = PyMatching per cluster --
  run uf_study/uf_check.py -d 7  -p 0.001 --blocks 20000 --naive-blocks 300
  run uf_study/uf_check.py -d 11 -p 0.001 --blocks 4000  --naive-blocks 60
  # -- gate G3: against fusion-blossom (union-find mode) and ldpc's UnionFindDecoder, same blocks ------------
  run uf_study/uf_ref.py -d 7  -p 0.001 --minutes 1.5 --workers "$W" --refs fb
  run uf_study/uf_ref.py -d 9  -p 0.001 --minutes 3   --workers "$W" --refs fb
  run uf_study/uf_ref.py -d 11 -p 0.001 --minutes 4   --workers "$W" --refs fb
  run uf_study/uf_ref.py -d 7  -p 0.001 --minutes 1.5 --workers "$W" --refs ldpc --chunk 2000
  run uf_study/uf_ref.py -d 9  -p 0.001 --minutes 2   --workers "$W" --refs ldpc --chunk 2000
  # -- main point (also gates G1, G2), then the other points; d = 7 only for gate G4 -------------------------
  run uf_study/uf_run.py -d 11 -p 0.001  --minutes 35 --workers "$W" --tag main
  run uf_study/uf_run.py -d 9  -p 0.001  --minutes 6  --workers "$W" --tag point
  run uf_study/uf_run.py -d 7  -p 0.001  --minutes 2  --workers "$W" --tag point
  run uf_study/uf_run.py -d 13 -p 0.001  --minutes 70 --workers "$W" --tag point
  run uf_study/uf_run.py -d 11 -p 0.0007 --minutes 40 --workers "$W" --tag point
fi
if [ "$STEP" = all ] || [ "$STEP" = d15 ]; then
  # -- optional: d = 15 (operational: MWPM makes too few errors for a ratio) ---------------------------------
  run uf_study/uf_run.py -d 15 -p 0.001 --minutes "${D15_MINUTES:-45}" --workers "$W" --tag point
fi
if [ "$STEP" = all ] || [ "$STEP" = summary ]; then
  run uf_study/summarize.py
  run uf_study/score.py
  run uf_study/figures.py
fi
