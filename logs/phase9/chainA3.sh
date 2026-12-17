#!/usr/bin/env bash
# Part A stage 2, second pass: zero-bit controls per signal model and the 2-bit MI scheme per model.
cd /data/tara/Pinball_FalsePositive/soft_bits
export OMP_NUM_THREADS=1
while pgrep -f "chainA2.sh" >/dev/null; do sleep 10; done
for k in s8r s8; do nice /home/tara/miniconda3/envs/pinball/bin/python -W ignore partA.py $k --procs 4 --stage 2 --best mi:1,comp:0.75,mi:2; done
