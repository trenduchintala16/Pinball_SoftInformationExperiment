#!/usr/bin/env bash
# Part A stage 2 (signal models, per-qubit variants) after stage 1, 4 processes, alongside part B.
cd /data/tara/Pinball_FalsePositive/soft_bits
PY=/home/tara/miniconda3/envs/pinball/bin/python
export OMP_NUM_THREADS=1
while pgrep -f "partA.py s8r --procs 22" >/dev/null; do sleep 10; done
nice $PY -W ignore partA.py s8r --procs 4 --stage 2 --best mi:1,comp:0.75
while pgrep -f "partA.py s8 --procs 22" >/dev/null; do sleep 10; done
nice $PY -W ignore partA.py s8 --procs 4 --stage 2 --best mi:1,comp:0.75
