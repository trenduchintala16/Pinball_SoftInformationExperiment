#!/bin/bash
# Phase 7 part D: one process per group (19 groups), one thread each, nice. Resumable (existing JSONs are skipped).
cd "$(dirname "$0")/.."
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs/phase7
for kg in "s8 circuit_2" "s8 circuit_4" "s8 circuit_6" "s8 circuit_8" "s8 circuit_10" "s8 circuit_12" "s8 circuit_14" "s8 circuit_16" "s8 circuit_18" "s8 circuit_20" "s8 circuit_22" "s8 circuit_24" \
          "s8r circuit_2" "s8r circuit_6" "s8r circuit_10" "s8r circuit_14" "s8r circuit_18" "s8r circuit_22" "s9 circuit_26"; do
  set -- $kg
  nice -n 10 $PY real_data/rigetti_leak.py $1 $2 >> logs/phase7/rigetti_$1_$2.log 2>&1 &
done
wait
echo ALLDONE
