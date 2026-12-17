#!/usr/bin/env bash
# Parallel helper: d=5 trace point on the cores freed by part A stage 1 (the main chain skips it when done).
cd /data/tara/Pinball_FalsePositive/soft_bits
export OMP_NUM_THREADS=1
while pgrep -f "partA.py s8 --procs 22" >/dev/null; do sleep 5; done
nice /home/tara/miniconda3/envs/pinball/bin/python -W ignore partB.py -d 5 --models trace_T1_50 --workers 18 --deadline 700 --qkind mi
