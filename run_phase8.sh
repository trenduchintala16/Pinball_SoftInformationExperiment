#!/usr/bin/env bash
# Phase 8: real analog readout data (Zenodo 10.5281/zenodo.13961129). Rerunnable end to end.
# Analysis only, no simulation. About 30 minutes on ~16 cores; needs 1.3 GB of disk for the raw data.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
mkdir -p logs/phase8 real_soft/data
run() { echo "== $*"; nice "$PY" -W ignore "$@" 2>&1 | tee "logs/phase8/$(basename "$1" .py)_$(echo "${@:2}" | tr ' /' '__').log"; }
run real_soft/download.py                 # skips files whose md5 already matches
run real_soft/tree.py                     # A: HDF5 trees
run real_soft/run_fits.py                 # cached per-qubit readout fits (skips existing), exact thresholds
run real_soft/partA_sanity.py             # A: linear boundary vs stored hard bits
run real_soft/partA_mismatch.py           # A: reordered-buffer blocks
run real_soft/partB.py                    # B: qubit-50 calibration, f_hard, error types
run real_soft/partB_model.py              # B: model-based f_hard, all qubits
run real_soft/partC.py s8 s8r ff s9       # C1-C5
OMP_NUM_THREADS=1 run real_soft/partC6_decode.py s8 s8r ff --procs 14   # C1, C6
run real_soft/partD.py s8 circuit_24 s8 circuit_8 s8 circuit_14 s8 circuit_18 s8r circuit_22 s8r circuit_6 s9 circuit_26 ff circuit_7
run real_soft/partD_extra.py              # one-sided band, session comparison, figures
run real_soft/partD_threshold.py          # threshold shift and hysteresis
