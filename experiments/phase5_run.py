'''
Phase 5 driver for D1-D6 (D7: seam_control.py).

  python3 phase5_run.py D1            # cluster census, full grid
  python3 phase5_run.py D2            # partial forwarding
  python3 phase5_run.py D3            # local exact decoding
  python3 phase5_run.py D4            # hybrid (selects best (k, g, m) first)
  python3 phase5_run.py D5            # safety at scale, d=11, p=1e-3
  python3 phase5_run.py D6            # cost model, d=11 and 15
  python3 phase5_run.py D3 --smoke    # d=5, 20k shots (set PHASE5_ART)

One JSON per (d, p) in artifacts/phase5/<name>/, written atomically.
Existing JSONs are skipped, partial points resume from
cache/phase5/ckpt. A failing point is logged with its traceback and the
remaining points still run. --skip-d drops distances (budget reductions).
'''

import argparse
import sys

import phase5_common as P
import phase3_common as C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exp", choices=["D1", "D2", "D3", "D4", "D5", "D6"])
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--skip-d", type=int, nargs="*", default=[])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--hours", type=float, default=None)
    a = ap.parse_args()
    exp = a.exp
    C.log(f"phase5 {exp} start; artifacts -> {P.ART}")
    ok = True
    if a.smoke:
        grid = [(5, 1e-3, a.shots or 20_000)]
    elif exp == "D5":
        grid = [(11, 1e-3, a.shots or 20_000_000)]
    elif exp == "D6":
        grid = [(d, p, a.shots or P.GRID_SHOTS[d]) for d in (11, 15)
                for p in P.GRID_P]
    else:
        grid = [(d, p, a.shots or P.GRID_SHOTS[d]) for d in P.GRID_D
                for p in P.GRID_P]
    grid = [g for g in grid if g[0] not in a.skip_d]
    extra = None
    if exp in ("D4", "D5"):
        best = P.best_config()
        C.log(f"{exp}: best config {best}")
        extra = {"best_config": best}
    hours = a.hours if a.hours is not None else (1.5 if exp == "D5"
                                                 and not a.smoke else None)
    for d, p, shots in grid:
        tag = "P5-D5" if exp == "D5" else "P5"
        ok &= C.guarded(P.run_point, exp, d, p, shots, hours=hours,
                        seed_tag=tag, extra=extra)
    C.log(f"phase5 {exp} finished" + ("" if ok else " WITH FAILURES"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
