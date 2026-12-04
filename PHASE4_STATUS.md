# Phase 4 status: time-resolved readout (branch `trace-readout`)

## Launched
- **When:** 2026-12-03 16:27:41 PST.
- **What:** `setsid nohup bash run_phase4.sh > logs/phase4/run_phase4.log 2>&1 &`
- **PID:** 1000259. It leads its own session (SID 1000259) with no controlling terminal.
- **Order:** E0 -> E1 -> E2 -> E3 -> E4 -> E5. After each experiment the script runs `summarize_phase4.py`, then commits `artifacts/phase4` and `RESULTS.md` and pushes. A failing experiment is logged and the script moves on.
- **Pre-registration:** `docs/phase4_predictions.md`, committed in 529f112 before launch.

## Resource plan
- **Machine at launch:** load average 7.0 (another user's jobs), 356 GB RAM free, 343 GB free on /data, GPUs idle and unused.
- **Workers:** 44 at nice 10 (`PHASE3_WORKERS=44`, `OMP_NUM_THREADS=1`), within the half-machine rule. E0 uses 12 processes.
- **Peak RAM:** under 45 GB. Each worker holds one forked readout library of about 150 MB plus a shot chunk of up to about 300 MB.
- **Disk:** about 2 GB of cached libraries in `cache/phase4/` (gitignored).
- **Expected wall time** (from timed chunks):

  | step | time | basis |
  |---|---|---|
  | E0 | 5-10 min | 13 libraries, 2^20 traces per state each |
  | E1 | about 10 min | |
  | E2 | about 30-40 min | 25 points, about 1 min each, 15 min cap per point |
  | E3 | about 65 min | 20M shots at 8.2 ms/shot / 44 workers; 1.5 h cap |
  | E4 | about 5 min | |
  | E5 | seconds | |

  **Total about 2-2.5 h, expected done around 18:45-19:00 PST.**
- **If the machine fills:** stop with `kill -- -1000259`, which kills the process group. Rerun the same launch command and it resumes: finished points are skipped, and E1b/E2/E3/E4 resume from `cache/phase4/ckpt/`. E3 is the item to shorten first (`--shots`).

## Check progress
```bash
cd /data/tara/Pinball_FalsePositive
ps -o pid,etime,cmd -g 1000259 | head          # still running?
tail -20 logs/phase4/run_phase4.log            # START/END/rc per experiment
tail -5 logs/phase4/E2.log                     # per-point lines (E0..E5 have own logs)
ls artifacts/phase4/*/                         # one JSON per finished point
git log --oneline -8                           # per-experiment result commits
```

## Summarize
```bash
/home/tara/miniconda3/envs/pinball/bin/python summarize_phase4.py
```
- The script is idempotent and works on partial results.
- It rewrites the "Phase 4" section of RESULTS.md between `<!-- PHASE4 START/END -->`, with a PARTIAL header listing pending experiments.
- It writes plots to `artifacts/phase4/plots/`.
- It prints the pre-registered predictions next to the measured values.
- The verdicts against `docs/phase4_predictions.md` are to be written by hand once everything is in.

## What was verified before launch
- **pytest:** 59/59 tests pass, 19 of them new in `tests/test_phase4.py`. Covered:
  - circuit stripping changes only `MR(5p)`/`MX(5p)`;
  - perfect readout gives m2d == the detector sampler, seed for seed;
  - frame map, vectorized syndromes;
  - calibration analytic == Monte Carlo;
  - D2 == D1 at T1 = inf;
  - D2 posterior calibrated;
  - library draws == direct generation;
  - HeraldRescue at threshold 1.0 with herald off == upstream;
  - herald overrides the veto;
  - T1 = inf pipeline coverage == the DEM pipeline at d = 7 (20k shots).
- **Smoke runs** of every script (d = 5, 20k shots; E0 with 10^4 traces) completed. Their outputs are in `cache/phase4/smoke/`, not committed.
