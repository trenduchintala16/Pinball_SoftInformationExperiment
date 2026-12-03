#!/usr/bin/env bash
# Phase 3 unattended run: D1 -> D2 -> D2x -> select best U -> D3 -> D4 -> D5.
#
# Launch (detached):
#   setsid nohup bash run_phase3.sh > logs/phase3/run_phase3.log 2>&1 &
# Each experiment logs to logs/phase3/<name>.log and writes JSON per point
# (atomic temp-file + rename) under artifacts/phase3/<name>/; points whose
# JSON exists are skipped, so re-running this script resumes. A failing
# experiment is logged (traceback in its log) and the script continues.
# After each experiment: summarize_phase3.py, then
#   git add artifacts/phase3 RESULTS.md && git commit && git push
# (only if the checkout is still on branch unknown-stage).
#
# Compute policy (shared machine): workers = cpu_count/2 - 1 (47 of 96),
# nice 10, OMP/MKL threads = 1.

set -u
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO"
PY="${PHASE3_PYTHON:-/home/tara/miniconda3/envs/pinball/bin/python}"
LOGDIR="$REPO/logs/phase3"
BRANCH="unknown-stage"
mkdir -p "$LOGDIR" artifacts/phase3
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONUNBUFFERED=1

ts() { date '+%Y-%m-%d %H:%M:%S'; }
say() { echo "[$(ts)] $*"; }

say "run_phase3.sh start, PID $$, repo $REPO"
say "machine: $(uptime)"
free -g | head -2
FREE_GB=$(df -BG --output=avail "$REPO" | tail -1 | tr -dc '0-9')
say "free disk on output filesystem: ${FREE_GB} GB"
if [ "${FREE_GB:-0}" -lt 10 ]; then
    say "REFUSING: less than 10 GB free on the output disk"; exit 1
fi

commit_push() {
    local name="$1"
    nice -n 10 "$PY" summarize_phase3.py >> "$LOGDIR/summarize.log" 2>&1 \
        || say "summarize_phase3.py failed (see logs/phase3/summarize.log)"
    local cur
    cur=$(git rev-parse --abbrev-ref HEAD)
    if [ "$cur" != "$BRANCH" ]; then
        say "NOT committing: checkout is on '$cur', not '$BRANCH'"; return
    fi
    git add artifacts/phase3 RESULTS.md
    if git diff --cached --quiet; then
        say "nothing new to commit after $name"; return
    fi
    git commit -q -m "phase3: $name results" && say "committed: phase3: $name results"
    git push -q origin "$BRANCH" && say "pushed" || say "git push FAILED (results committed locally)"
}

run_exp() {
    local name="$1"; shift
    local log="$LOGDIR/$name.log"
    say "=== $name: $* (log: logs/phase3/$name.log)"
    local t0=$SECONDS
    ( cd experiments && nice -n 10 "$PY" "$@" ) >> "$log" 2>&1
    local rc=$?
    local dt=$(( SECONDS - t0 ))
    if [ $rc -ne 0 ]; then
        say "!!! $name FAILED (exit $rc) after ${dt}s; tail of its log:"
        tail -25 "$log" | sed 's/^/    /'
    else
        say "=== $name finished OK in ${dt}s"
    fi
    commit_push "$name"
}

# Priority order (task section D; D2x and the selection step are the
# pre-registered additions, see docs/phase3_preregistration.md)
run_exp forwarded_census   forwarded_census.py
run_exp unknown_sweep      unknown_sweep.py
run_exp unknown_sweep_d7x  unknown_sweep.py -d 7 -e 0.0005 0.001 -n 5000000 \
                           -o "$REPO/artifacts/phase3/unknown_sweep_d7x"
run_exp select_best_u      select_best_u.py
run_exp safety_at_scale    safety_at_scale.py
run_exp continuous_ler     continuous_ler.py
run_exp calibrated_unknown calibrated_unknown.py

say "run_phase3.sh done. Total ${SECONDS}s"
say "machine: $(uptime)"
