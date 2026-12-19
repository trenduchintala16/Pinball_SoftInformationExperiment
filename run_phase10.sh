#!/usr/bin/env bash
# Phase 10 (Promatch study): reruns everything. Finished points are skipped (delete artifacts/phase10/{main,
# chain,soft,extra}/<point>.json to redo one). About 8 hours on 46 cores. Everything runs under nice.
#
#   ./run_phase10.sh            all steps
#   ./run_phase10.sh summary    only the summary, tables and figures from the stored results
#
# artifacts/phase10/predictions.json was committed before any of this was run and is not touched here.
set -uo pipefail
cd "$(dirname "$0")"
PY=${PY:-/home/tara/miniconda3/envs/pinball/bin/python}
W=${WORKERS:-46}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=8 WORKERS=$W PY
mkdir -p logs/phase10 artifacts/phase10/gates cache/phase10
STEP=${1:-all}

if [ "$STEP" = all ]; then
  # -- A3: upstream Promatch (read-only reference), built out of tree --------------------------------------
  U=third_party/Promatch; B=third_party/promatch_build
  if [ ! -d "$U" ]; then
    git clone --recursive https://github.com/nargesalavi/Promatch "$U"    # commit used here: 78929be
  fi
  if [ ! -x "$B/promatch" ]; then
    mkdir -p "$B" && (cd "$B" && cmake ../Promatch -DCMAKE_BUILD_TYPE=Release > cmake.log 2>&1 \
      && nice make -j 16 promatch > make.log 2>&1) || echo "upstream build failed: A3 is skipped"
  fi
  if [ -x "$B/promatch" ]; then
    [ -x "$B/pm_driver" ] || bash promatch_study/upstream/build_driver.sh
    for d in 11 13; do
      F=cache/phase10/up_d${d}_p1e-4
      mkdir -p "$F"
      [ -f "$F/graph.txt" ] || nice "$B/pm_driver" dump $d 0.0001 "$F" > logs/phase10/dump$d.log 2>&1
      kmax=$([ $d = 11 ] && echo 30 || echo 29)
      for s in 1 2 3 4; do
        [ -f "$F/buckets_seed$s.txt" ] || nice "$B/pm_driver" bucket $d 0.0001 "$F" 6 $kmax 4000 $s \
          > logs/phase10/bucket${d}_$s.log 2>&1 &
      done
      wait
      nice "$PY" -W ignore promatch_study/a3_compare.py "$F" --out artifacts/phase10/gates/a3_d$d.json \
        > logs/phase10/a3_d$d.log 2>&1
    done
    nice "$PY" promatch_study/a4_latency.py > logs/phase10/a4_latency.log 2>&1   # latency per bucket (A4)
  fi
  # -- graph equivalence with upstream, A5 (cap never reached = MWPM exactly) ------------------------------
  nice "$PY" -W ignore promatch_study/gates.py > logs/phase10/gates.log 2>&1
  # -- main pass: A4 by direct sampling, Parts C, D, B (compiled variants), K2 ----------------------------
  bash promatch_study/run_main.sh > logs/phase10/run_main.out 2>&1
  # -- K1 and Part B with phase 5 partial forwarding (Pinball is the slow part) ---------------------------
  bash promatch_study/run_chain.sh > logs/phase10/run_chain.out 2>&1
  # -- Parts E and F (true fault record, one confidence bit) ----------------------------------------------
  bash promatch_study/run_soft.sh > logs/phase10/run_soft.out 2>&1
  # -- supplementary pass: weight comparisons with a sound tolerance, strict single-scan variant ----------
  bash promatch_study/run_extra.sh > logs/phase10/run_extra.out 2>&1
  # -- diagnostic: which blocks the extra errors come from -------------------------------------------------
  nice "$PY" -W ignore promatch_study/anatomy.py -d 11 -p 0.001 --chunks 400 --workers "$W" \
    > logs/phase10/anatomy_d11.log 2>&1
fi

nice "$PY" -W ignore promatch_study/summarize.py 2>&1 | tee logs/phase10/summarize.log
nice "$PY" -W ignore promatch_study/tables.py 2>&1 | tee -a logs/phase10/summarize.log
nice "$PY" -W ignore promatch_study/score.py 2>&1 | tee -a logs/phase10/summarize.log
nice "$PY" -W ignore promatch_study/figures.py 2>&1 | tee -a logs/phase10/summarize.log
