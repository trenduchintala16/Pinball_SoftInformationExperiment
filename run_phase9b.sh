#!/usr/bin/env bash
# Phase 9b: does the simulated soft gain match the device once readout error matches? Rerunnable end to end;
# every step skips work whose output already exists. About 1.5 hours on 48 processes at nice priority.
# Needs the phase 9 code (soft_bits/) and, for part B only, the phase 8 raw data (real_soft/data/).
set -uo pipefail
cd "$(dirname "$0")/soft_bits_9b"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-48}
export OMP_NUM_THREADS=1
mkdir -p ../logs/phase9b
run() { echo "== $*"; nice "$PY" -W ignore "$@" 2>&1 | tee -a "../logs/phase9b/$(basename "$1" .py).log"; return "${PIPESTATUS[0]}"; }
# gates (predictions: artifacts/phase9b/predictions.json, committed first)
run gate_g1a.py --d 5 --chunks 20 --workers 20 || { echo "G1a failed: stop"; exit 2; }
run sweep9b.py -d 5 -q 0.005 0.03 --workers "$W"            # the gate points are the sweep's own cells
run reference_g2.py --workers 32
run summary9b.py > /dev/null
"$PY" - <<'PYE' || { echo "a gate failed: stop"; exit 2; }
import json, sys
g = json.load(open("../artifacts/phase9b/results.json"))["gates"]; print({k: v.get("pass") for k, v in g.items()})
sys.exit(0 if all(g[k]["pass"] for k in ("G1a", "G1b", "G2")) else 1)
PYE
run gate_g1a.py --d 7 --chunks 8 --n 2500 --workers 32      # extra check of the d = 7 path (Pinball forwarding)
# part A: the sweep
run sweep9b.py -d 5 -q 0.05 0.04 0.02 0.01 --workers "$W"
run sweep9b.py -d 7 -q 0.05 0.04 0.03 0.02 0.01 0.005 --workers "$W"
# diagnostic, not used in the verdict: only the mid-circuit readouts get the raised error
run sweep9b.py -d 5 7 -q 0.05 0.03 --qdata 0.005 --workers "$W"
# part B: one device-matched point
run partB_device.py --workers 12
run summary9b.py
run figure9b.py
# extra, added after the first results (artifacts/phase9b/predictions_addendum.json): f chosen so that the
# measured f_hard at 5% readout error equals the device's 0.855 and the phase 9 row's 0.88
( cd . && run sweep9b.py -d 5 7 -q 0.05 --fs 0.129 0.29 --tag _fmatch --workers "$W" && run summary9b.py && run figure9b.py )
