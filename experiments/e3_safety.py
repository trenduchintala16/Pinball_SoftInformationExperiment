'''
Phase 4, E3: safety at scale. d = 11, p = 1e-3, T1 = 50 us, random frame.
All four QEC discriminators {D0, D1, D2, D3K8} with upstream, R(0.001) and
HeraldRescue on paired samples. The "best trace discriminator" is chosen
afterwards by the pre-registered rule (docs/phase4_predictions.md); running
all four costs little extra, because identical windows are decoded once.
20M shots or 1.5 h, whichever comes first. Checkpointed every 5 min and
resumable. New wrong windows are counted against the same discriminator's
upstream and against D0 upstream, on paired samples.

Usage: python3 e3_safety.py [--shots 20000000] [--deadline 5400]
'''

import argparse
from os import path

import phase4_common as C
from src.trace_readout import QEC_DISCRIMINATORS


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots", type=int, default=20_000_000)
    ap.add_argument("--deadline", type=float, default=5400.0)
    ap.add_argument("-d", type=int, default=11)
    ap.add_argument("--chunk", type=int, default=5000)
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E3"))
    a = ap.parse_args()
    fn = path.join(a.outdir, f"d={a.d}_p=0.001_T1=50.json")
    C.guarded(C.run_qec_point, fn, a.d, 1e-3, ("si1000", 1e-3, 50, 0.0),
              QEC_DISCRIMINATORS, a.shots, min(a.chunk, a.shots),
              deadline_s=a.deadline, seed_tag="E3", ckpt_every_s=300)
    if path.exists(fn):
        C.log("\n" + C.fmt_point(C.load_json(fn)))


if __name__ == "__main__":
    main()
