# Phase 3 run status

**Launched:** 2026-12-03 11:29:01 PST on the shared 96-core host, from
`/data/tara/Pinball_FalsePositive`, branch `unknown-stage` (code commit
`3d27c8a`).

```bash
setsid nohup bash run_phase3.sh > logs/phase3/run_phase3.log 2>&1 &
```

**PID:** 928870 (`bash run_phase3.sh`, its own session/process group,
no controlling terminal). Python workers run at `nice 10` with
47 processes (half the machine minus one, per the shared-host compute
rule; phase 2 used 95). OMP/MKL threads are 1.

Machine at launch: load 12.0 (another user's jobs on ~10 cores),
459 GB RAM available, 346 GB free on `/data`.

## What runs, in order

| step | script | grid | expected wall time (47 workers) |
|---|---|---|---|
| D1 forwarded census | `experiments/forwarded_census.py` | d 9/11/15 x p 5e-4, 1e-3; 300k/200k/100k shots | ~5 min |
| D2 stage-U sweep | `experiments/unknown_sweep.py` | d 7/9/11/15 x p x f_hard {0,0.3,0.6} x u (6) x k (1-3) x use_R x tiebreak; 500k/300k/200k/100k | ~10-15 min |
| D2x d=7 safety supplement | same, `-d 7 -n 5000000` | pre-registered addition (selection needs > ~9 wrong windows) | ~5-10 min |
| best-U selection | `experiments/select_best_u.py` | pre-registered rule -> `artifacts/phase3/best_u.json` | seconds |
| D3 safety at scale | `experiments/safety_at_scale.py` | d=11, p=1e-3, f_hard=0.6; 30 M shots or 2 h | ~50 min |
| D4 continuous operation | `experiments/continuous_ler.py` | d=7, p=1e-3, W=5, f_hard=0.6; 2 M runs or 1 h | ~20-30 min |
| D5 calibrated rerun | `experiments/calibrated_unknown.py` | d=11 (2 M) and d=15 (1 M), p=1e-3, mu=2.512, f_hard=0.5 | ~15 min |

**Expected finish: ~13:15 PST** (about 1.75 h). The time caps bound the
worst case at roughly 16:00 PST (D2 has a 90-min per-(d,p) backstop, D3
2 h, D4 1 h). The brief's ~6.5 h estimate assumed per-subset search
over every grid point. Here one bitmask-pruned search per window serves
all 72 stage-U settings (see docs/unknown_stage.md section 7), and a
benchmark measured 0.2-0.6 ms per search.

After each step the script runs `summarize_phase3.py`, then
`git add artifacts/phase3 RESULTS.md`, commit `phase3: <step> results`,
and push. It only commits while the checkout is on `unknown-stage`. A
failing step is logged (with a traceback in its own log) and the script
moves on. Every point writes its JSON atomically, and re-running
`bash run_phase3.sh` skips finished points and resumes D3/D4 from
their 5-minute checkpoints.

## Check progress

```bash
cd /data/tara/Pinball_FalsePositive
tail logs/phase3/run_phase3.log          # step-level progress
tail logs/phase3/<step>.log              # per-experiment detail
ps -o pid,etime,cmd -p 928870            # still running?
```

## Summarize (any time, idempotent)

```bash
cd /data/tara/Pinball_FalsePositive
/home/tara/miniconda3/envs/pinball/bin/python summarize_phase3.py
```

This rewrites the Phase 3 section of RESULTS.md, with a "PARTIAL ...
pending" header until every step is in, and writes plots to
`artifacts/phase3/plots/` and `artifacts/phase3/SUMMARY.md`.
The interpretation against the pre-registered decision rules
(`docs/phase3_preregistration.md`) still has to be written by hand once
everything is in.

## Things to know before reading results

- **Smoke-run signals, from 20k shots, so not results:** at loose
  thresholds (u <= 0.003, k >= 2) stage U accepted many locally
  consistent but false explanations, and wrong windows rose. At strict
  thresholds it matched R's ~95% true-misread rate. The best-U selection
  rule (d = 7 safety constraint over 5.5 M pooled shots) is what guards
  D3-D5 against this.
- **Continuous operation (D4):** with the specified spliced Pauli frame,
  the smoke runs showed every predecoder, upstream included, several
  times worse than MWPM-only. The cause is patterns straddling window
  cuts being half-resolved locally. D4 therefore also reports a
  "raw-history fallback" bound as a matched control.
- All stage-R/U numbers come from the synthetic soft-readout model
  (optimistic) unless they are D5's calibrated rows.
