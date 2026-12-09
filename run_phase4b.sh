#!/bin/bash
# Phase 4b runner. Usage: run_phase4b.sh B0 B1 B2 ...   (any subset, in order)
# Each experiment logs to logs/phase4b/<exp>.log and writes one JSON per
# point to artifacts/phase4b/<exp>/ (atomic; existing points are skipped;
# long points resume from cache/phase4b/ckpt/). After each experiment the
# artifacts are committed and pushed. A failing experiment is logged and
# the script moves on.
# Launch: setsid nohup bash run_phase4b.sh B0 B1 B2 > logs/phase4b/run_a.log 2>&1 &
set -u
cd "$(dirname "$0")"
PY=/home/tara/miniconda3/envs/pinball/bin/python
unset PHASE4B_ART PHASE4B_CKPT PHASE4B_NLIB PHASE4B_LIBDIR
# compute budget: at most half the 96-core shared host, at nice 10
export PHASE3_WORKERS=${PHASE3_WORKERS:-46}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs/phase4b artifacts/phase4b

ts() { date '+%Y-%m-%d %H:%M:%S'; }

commit() {
    local name=$1
    for attempt in 1 2 3; do
        if git add artifacts/phase4b && \
           { git diff --cached --quiet || git commit -q -m "phase4b: $name results

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"; } && \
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
    ( cd experiments && nice -n 10 "$PY" "$@" ) >> "logs/phase4b/$name.log" 2>&1
    local rc=$?
    local t1=$(date +%s)
    echo "[$(ts)] END $name rc=$rc wall=$((t1 - t0))s"
    if [ $rc -ne 0 ]; then
        echo "[$(ts)] $name FAILED (rc=$rc); tail of its log:"
        tail -20 "logs/phase4b/$name.log"
    fi
    commit "$name"
}

echo "[$(ts)] phase 4b start, PID $$, workers $PHASE3_WORKERS, experiments: $*"
uptime
for exp in "$@"; do
    case $exp in
        B0) run B0 b0_calibration.py --procs 20 ;;
        B1) run B1 b1_roc.py --procs 9 ;;
        B2) run B2 b2_cost.py ;;
        B3) run B3 b3_system.py ;;
        B4) run B4 b4_matched.py ;;
        B5) run B5 b5_safety.py ;;
        B6) run B6 b6_device.py ;;
        *) echo "unknown experiment $exp" ;;
    esac
done
echo "[$(ts)] phase 4b DONE: $*"
