#!/usr/bin/env bash
# Part B launch chain: d=5 once the s8r part A job has finished (22 workers), d=7 and d=9 once s8 has (44).
cd /data/tara/Pinball_FalsePositive/soft_bits
PY=/home/tara/miniconda3/envs/pinball/bin/python
export OMP_NUM_THREADS=1
while pgrep -f "partA.py s8r --procs 22" >/dev/null; do sleep 10; done
nice $PY -W ignore partB.py -d 5 --workers 22 --deadline 700 --qkind mi
while pgrep -f "partA.py s8 --procs 22" >/dev/null; do sleep 10; done
nice $PY -W ignore partB.py -d 7 --workers 44 --deadline 660 --qkind mi
nice $PY -W ignore partB.py -d 9 --workers 44 --deadline 930 --qkind mi
