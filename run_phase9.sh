#!/usr/bin/env bash
# Phase 9: bits of readout confidence for the full decoder. Rerunnable end to end; every step skips work
# whose output already exists. About 3 hours on 44 cores. Needs the phase 8 raw data (real_soft/data/, see
# docs/phase8_data.md; run_phase8.sh downloads it) and the phase 4b trace library in cache/phase4b/
# (rebuilt automatically if missing).
set -uo pipefail
cd "$(dirname "$0")/soft_bits"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-44}
export OMP_NUM_THREADS=1
mkdir -p ../logs/phase9
run() { echo "== $*"; nice "$PY" -W ignore "$@" 2>&1 | tee -a "../logs/phase9/$(basename "$1" .py).log"; }
"$PY" ../real_soft/download.py                         # skips files whose md5 already matches
run -m pytest -q test_quantizers.py test_partB.py
run partA1_baseline.py --procs 24 || { echo "A1 baseline mismatch: stop"; exit 2; }
run partA.py s8  --procs "$W"                           # A2-A5 (stage 1)
run partA.py s8r --procs "$W"
run partA.py s8  --procs "$W" --stage 2 --best mi:1,comp:0.75   # A6 and per-qubit variants
run partA.py s8r --procs "$W" --stage 2 --best mi:1,comp:0.75
run partA_summary.py
run partB_validate.py --workers 16                      # B1 reference
run partB.py -d 5 --workers "$W" --deadline 700 --qkind mi
run partB.py -d 7 --workers "$W" --deadline 660 --qkind mi
run partB.py -d 9 --workers "$W" --deadline 930 --qkind mi
run partB_summary.py
run partB_figure.py
