'''
Phase 4b, B4: stage R at matched false-alarm rate.

Grid: d in {7, 11, 15}, p = 1e-3, T1 in {20, 50, 100} us. Shots 2M / 600k
/ 300k (twice the brief). Every discriminator in QEC_DISCS, on paired samples. For each
discriminator the flag threshold is set so that the fraction of its
CORRECT readouts that are flagged (in the library the simulation draws
from) is 1e-4, 1e-3 or 1e-2:
  rule R   flag = confidence > t                       (all three FPRs)
  rule HR  flag = confidence > t' or herald            (FPR = 1e-2 only;
           below the herald floor it is unreachable, see
           docs/phase4b_predictions.md, definition 2)
plus, for D0, D3K8 and D2, the phase-4 operating point (phase-4 confidence
> 0.001, "P4") so the phase-4 coverage figures are re-measured on the same
samples together with their true-rescue fraction.

Per configuration: coverage, gain over the same discriminator's upstream
and over D0 upstream, forwarded fraction, traffic reduction, wrong
windows, rescues per window, true-rescue fraction (a rescue is "true"
when at least one of its hypothesized readouts was really misread), and
the coverage above the misread oracle (windows the configuration resolved
for which the oracle, given the true misreads of that discriminator, finds
no correct explanation of size <= 3), restricted and unrestricted.

Usage: python3 b4_matched.py [-d 15 11 7] [--T1 50 20 100]
                             [--shots15 150000] [--deadline 1500]
'''
import argparse
from os import path

import phase4b_common as B

# 2x the brief (1M / 300k / 150k): the timed cost allows it within budget
SHOTS = {5: 20_000, 7: 2_000_000, 11: 600_000, 15: 300_000}
BRIEF_SHOTS = {5: 20_000, 7: 1_000_000, 11: 300_000, 15: 150_000}
FPRS = (1e-4, 1e-3, 1e-2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[15, 11, 7])
    ap.add_argument("--T1", nargs="*", type=int, default=[50, 20, 100])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--shots15", type=int, default=None)
    ap.add_argument("--deadline", type=float, default=1500.0)
    ap.add_argument("--no_oracle", action="store_true")
    # supplementary runs (not in the brief's grid): other FPRs / subsets
    ap.add_argument("--fprs", nargs="*", type=float, default=list(FPRS))
    ap.add_argument("--discs", nargs="*", default=list(B.QEC_DISCS))
    ap.add_argument("--plain", action="store_true",
                    help="rule R only: no HR and no phase-4 point")
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B4"))
    a = ap.parse_args()
    p = 1e-3
    for T1 in a.T1:
        key = B.t1_key(p, T1)
        lib = B.get_lib(key)
        discs = tuple(a.discs)
        cfgs, notes = B.make_configs(
            lib, discs, tuple(a.fprs),
            herald_fprs=() if a.plain else (1e-2,),
            p4=() if a.plain else tuple(k for k in B.MAIN3 if k in discs))
        for nt in notes:
            B.log(f"T1={T1}: {nt}")
        for d in a.distances:
            shots = a.shots or (a.shots15 if d == 15 and a.shots15
                                else SHOTS[d])
            fn = path.join(a.outdir, f"d={d}_p={p:g}_T1={T1}.json")
            B.log(f"B4 point d={d} T1={T1} shots={shots} "
                  f"configs={len(cfgs)}")
            ok = B.guarded(B.run_point, fn, d, p, key, discs, cfgs,
                           shots, oracle=not a.no_oracle,
                           deadline_s=a.deadline, seed_tag="B4",
                           extra={"config_notes": notes,
                                  "planned_shots": SHOTS[d],
                                  "brief_shots": BRIEF_SHOTS[d]})
            if ok and path.exists(fn):
                B.log("\n" + B.fmt_point(
                    B.load_json(fn), discs=B.MAIN3,
                    cfg_filter=lambda e: e["disc"] in B.MAIN3))


if __name__ == "__main__":
    main()
