#!/usr/bin/env bash
# Phase 5 runner: run the named experiments in order, each with its own
# log in logs/phase5/, then commit and push artifacts/phase5.
#   bash run_phase5.sh D1 D2 D3 D4      (then D5 D6 D7)
# Resumable: finished points are skipped, partial points resume from
# cache/phase5/ckpt. A failing experiment is logged and the next one runs.
# Compute policy (shared machine): 47 of 96 cores, nice 10, 1 thread each.
set -u
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${PHASE5_PYTHON:-/home/tara/miniconda3/envs/pinball/bin/python}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p logs/phase5 artifacts/phase5
ts() { date '+%Y-%m-%d %H:%M:%S'; }
FREE_GB=$(df -BG --output=avail . | tail -1 | tr -dc '0-9')
echo "[$(ts)] machine: $(uptime) | free disk ${FREE_GB} GB | $(free -g | sed -n 2p)"
if [ "${FREE_GB:-0}" -lt 10 ]; then echo "REFUSING: <10 GB free"; exit 1; fi
for EXP in "$@"; do
    echo "[$(ts)] ==== $EXP start"
    T0=$(date +%s)
    if [ "$EXP" = "D7" ]; then
        (cd experiments && nice -n 10 "$PY" seam_control.py) >> logs/phase5/$EXP.log 2>&1
    else
        (cd experiments && nice -n 10 "$PY" phase5_run.py $EXP ${PHASE5_EXTRA:-}) >> logs/phase5/$EXP.log 2>&1
    fi
    RC=$?
    T1=$(date +%s)
    echo "[$(ts)] ==== $EXP exit $RC after $((T1-T0)) s (~$(( (T1-T0)*47/3600 )) core-h at 47 workers)"
    [ $RC -ne 0 ] && echo "[$(ts)] $EXP FAILED or had failing points; see logs/phase5/$EXP.log"
    if [ "$(git rev-parse --abbrev-ref HEAD)" = "cluster-census" ]; then
        git add artifacts/phase5
        git diff --cached --quiet || { git commit -qm "phase5: $EXP results

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>" && git push -q && echo "[$(ts)] committed and pushed $EXP"; }
    else
        echo "[$(ts)] NOT committing: not on cluster-census"
    fi
done
echo "[$(ts)] run_phase5.sh done: $*"
