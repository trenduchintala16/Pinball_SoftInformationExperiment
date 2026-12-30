#!/usr/bin/env bash
# Phase 11 (do the Promatch fixes combine?): reruns everything. Finished steps are skipped (delete the json
# under artifacts/phase11/<step>/ to redo one). About 7 hours on 46 cores, everything under nice.
#
#   ./run_phase11.sh            all steps
#   ./run_phase11.sh summary    only the summary, tables, score and figures from the stored results
#
# artifacts/phase11/predictions.json was committed before any of this was written or run and is not
# touched here. artifacts/phase11/partA_choice.json (the pass style) was committed before the main pass.
set -uo pipefail
cd "$(dirname "$0")"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8
mkdir -p logs/phase11 artifacts/phase11/gates
STEP=${1:-all}
run() { nice "$PY" -W ignore "$@" 2>&1 | tee -a logs/phase11/run.log; }

if [ "$STEP" = all ]; then
  # -- gates: G2 (cap never reached = MWPM exactly), G1 (phase 10 numbers on new seeds) ---------------------
  run promatch_combined/pc_gates.py
  run promatch_combined/pc_run.py --set gate -d 11 -p 0.001 --minutes 12 --workers "$W" --conf-every 2 --target 100000
  run promatch_combined/pc_g1.py gate
  # -- Part A: pilot of 20 M blocks, kept separate from every later block; writes partA_choice.json --------
  run promatch_combined/pc_run.py --set pilot -d 11 -p 0.001 --minutes 30 --workers "$W" --max-chunks 400 --target 100000
  [ -f artifacts/phase11/partA_choice.json ] || run promatch_combined/pc_partA.py
  # -- Part B: main point (ladder, leave-one-out, grid, cap 16 reference), then the other points ------------
  run promatch_combined/pc_run.py --set main  -d 11 -p 0.001  --minutes 90  --workers "$W" --conf-every 1
  run promatch_combined/pc_run.py --set point -d 11 -p 0.0007 --minutes 90  --workers "$W" --conf-every 4
  run promatch_combined/pc_run.py --set point -d 13 -p 0.001  --minutes 150 --workers "$W" --conf-every 4
  run promatch_combined/pc_run.py --set point -d 9  -p 0.001  --minutes 30  --workers "$W" --conf-every 1
  run promatch_combined/pc_run.py --set point -d 11 -p 0.0005 --minutes 45  --workers "$W" --conf-every 4
  # -- Part D3 / D4: weight precision and referee ties for the best design ---------------------------------
  run promatch_combined/pc_hw.py -d 11 -p 0.001 --minutes 30 --workers "$W"
  # -- Part E (exploratory): hand over by groups ------------------------------------------------------------
  run promatch_combined/pc_groups.py -d 11 -p 0.001 --minutes 40 --workers "$W"
fi

run promatch_combined/summarize.py
run promatch_combined/score.py
run promatch_combined/figures.py
