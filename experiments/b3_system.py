'''
Phase 4b, B3: what better readout buys the whole system, with no rescue.

For each discriminator's hard bits, d in {5, 7}, p = 1e-3, T1 in
{20, 50, 100} us, on paired samples (same true records, same physical
trace per measurement for every discriminator, same true records across
T1):
- raw misread rate per prepared state (X-ancilla readouts in context; the
  library values are in B1);
- MWPM-only logical error rate. Matching graph: the standard SI1000
  circuit DEM at the same p (readout flip 5p), the same for every
  discriminator. Shots chosen for >= 200 logical errors (cap 10M);
- upstream Pinball coverage and wrong-window rate.
Upstream coverage at d = 11 and 15 comes from the B4 points (same
worker), and is collected by summarize_phase4b.py.

Usage: python3 b3_system.py [-d 5 7] [--T1 20 50 100] [--shots N]
'''
import argparse
from os import path

import phase4b_common as B

SHOTS = {5: 2_000_000, 7: 4_000_000}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int, default=[5, 7])
    ap.add_argument("--T1", nargs="*", type=int, default=[50, 20, 100])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--deadline", type=float, default=1200.0)
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B3"))
    a = ap.parse_args()
    p = 1e-3
    for T1 in a.T1:
        for d in a.distances:
            shots = a.shots or SHOTS[d]
            fn = path.join(a.outdir, f"d={d}_p={p:g}_T1={T1}.json")
            B.log(f"B3 point d={d} T1={T1} shots={shots}")
            ok = B.guarded(B.run_point, fn, d, p, B.t1_key(p, T1),
                           B.QEC_DISCS, [], shots, mwpm=True,
                           deadline_s=a.deadline, seed_tag="B3")
            if ok and path.exists(fn):
                r = B.load_json(fn)
                B.log("\n" + B.fmt_point(r))
                few = [k for k, e in r["per_disc"].items()
                       if e["mwpm_n_err"] < 200]
                if few:
                    B.log(f"WARNING: fewer than 200 MWPM errors for {few}")


if __name__ == "__main__":
    main()
