'''
Phase 4b, B6: device-calibrated readout. Readout total boxcar error 1.2%
at T1 = 23 us (Ali et al. arXiv:2403.00706, Appendix A); circuit noise
SI1000 at p = 1e-3. d in {7, 11}. Discriminators D0, D3K8, D2 on paired
samples. The rescue threshold is swept as a matched false-alarm rate
(rule R): FPR in {1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2}, plus
the phase-4 operating point (P4) as the reference that showed about 23
new wrong windows per million at d = 7. MWPM runs on the same detectors.
Shots: 4M at d = 7, 1M at d = 11. Label [device].

Usage: python3 b6_device.py [-d 7 11] [--shots N]
'''
import argparse
from os import path

import phase4b_common as B

SHOTS = {5: 20_000, 7: 4_000_000, 11: 1_000_000}
FPRS = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[7, 11])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--deadline", type=float, default=1500.0)
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B6"))
    a = ap.parse_args()
    key = ("device",)
    lib = B.get_lib(key)
    cfgs, _ = B.make_configs(lib, B.MAIN3, FPRS, p4=B.MAIN3)
    for d in a.distances:
        shots = a.shots or SHOTS[d]
        fn = path.join(a.outdir, f"d={d}_p=0.001_device.json")
        B.log(f"B6 point d={d} shots={shots} configs={len(cfgs)}")
        B.guarded(B.run_point, fn, d, 1e-3, key, B.MAIN3, cfgs, shots,
                  mwpm=True, deadline_s=a.deadline, seed_tag="B6")
        if path.exists(fn):
            B.log("\n" + B.fmt_point(B.load_json(fn)))


if __name__ == "__main__":
    main()
