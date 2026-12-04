'''
Phase 4, E4: device-calibrated readout (sensitivity check). Readout total
boxcar assignment error 1.2 % at T1 = 23 us (Ali et al. arXiv:2403.00706,
Appendix A), T_RO = 420 ns. The circuit noise stays SI1000 at p = 1e-3, so
only the readout is device scale (1.2 % instead of 5p = 0.5 %). d in
{7, 11}. All four QEC discriminators with upstream, R(0.001) and
HeraldRescue. 1M shots at d = 7, 300k at d = 11, with a 15-minute cap per
point. Label [device].

Usage: python3 e4_device.py [-d 7 11] [--shots N]
'''

import argparse
from os import path

import phase4_common as C
from src.trace_readout import QEC_DISCRIMINATORS

SHOTS = {5: 20_000, 7: 1_000_000, 11: 300_000}
CHUNK = {5: 2000, 7: 5000, 11: 2000}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[7, 11])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--deadline", type=float, default=900.0)
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E4"))
    a = ap.parse_args()
    for d in a.distances:
        shots = a.shots or SHOTS[d]
        fn = path.join(a.outdir, f"d={d}_p=0.001_device.json")
        C.guarded(C.run_qec_point, fn, d, 1e-3, ("device",),
                  QEC_DISCRIMINATORS, shots, min(CHUNK[d], shots),
                  deadline_s=a.deadline, seed_tag="E4")
        if path.exists(fn):
            C.log("\n" + C.fmt_point(C.load_json(fn)))


if __name__ == "__main__":
    main()
