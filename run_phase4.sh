#!/bin/bash
# Phase 4 runner: E0-E5 in priority order, each with its own log in
# logs/phase4/. Results go to artifacts/phase4/<exp>/, one JSON per point,
# written atomically. Resumable: points whose JSON exists are skipped, and
# long points resume from checkpoints in cache/phase4/ckpt/. After each
# experiment: summarize, then commit artifacts + RESULTS.md and push. A
# failing experiment is logged and the script moves on.
#
# Launch: setsid nohup bash run_phase4.sh > logs/phase4/run_phase4.log 2>&1 &
set -u
cd "$(dirname "$0")"
PY=/home/tara/miniconda3/envs/pinball/bin/python
unset PHASE4_ART PHASE4_CKPT PHASE4_NLIB PHASE4_RESULTS
# compute budget: at most half the 96-core shared host, at nice 10
export PHASE3_WORKERS=${PHASE3_WORKERS:-44}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs/phase4 artifacts/phase4

ts() { date '+%Y-%m-%d %H:%M:%S'; }

commit() {
    local name=$1
    for attempt in 1 2 3; do
        if git add artifacts/phase4 RESULTS.md && \
           { git diff --cached --quiet || git commit -q -m "phase4: $name results"; } && \
           git push -q origin trace-readout; then
            echo "[$(ts)] committed + pushed $name"
            return 0
        fi
        echo "[$(ts)] commit/push attempt $attempt for $name failed; retrying"
        sleep 20
    done
    echo "[$(ts)] WARNING: could not commit/push $name"
}

run() {
    local name=$1; shift
    echo "[$(ts)] START $name: $*"
    local t0=$(date +%s)
    ( cd experiments && nice -n 10 "$PY" "$@" ) > "logs/phase4/$name.log" 2>&1
    local rc=$?
    local t1=$(date +%s)
    echo "[$(ts)] END $name rc=$rc wall=$((t1 - t0))s"
    if [ $rc -ne 0 ]; then
        echo "[$(ts)] $name FAILED (rc=$rc); tail of its log:"
        tail -20 "logs/phase4/$name.log"
    fi
    nice -n 10 "$PY" summarize_phase4.py >> logs/phase4/summarize.log 2>&1 \
        || echo "[$(ts)] summarize failed after $name"
    commit "$name"
}

echo "[$(ts)] phase 4 start, PID $$, workers $PHASE3_WORKERS"
uptime
run E0 e0_discriminators.py --procs 12
run E1 e1_pipeline_validation.py
run E2 e2_coverage.py
run E3 e3_safety.py
run E4 e4_device.py
run E5 e5_hardware_cost.py
echo "[$(ts)] phase 4 DONE"
