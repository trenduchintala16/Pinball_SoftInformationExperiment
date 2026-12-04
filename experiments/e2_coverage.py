'''
Phase 4, E2: coverage and safety grid in the measurement-level pipeline.

d in {7, 11, 15}, p in {1e-3, 5e-4}, T1 in {50, 20, 100} us, then T1 = inf
as a matched control on the same true records. Discriminators {D0, D1, D2,
D3K8} and predecoders {upstream, R(t = 0.001), HeraldRescue(t = 0.001)} are
all evaluated on identical true records and identical physical traces.
Shots: 1M at d = 7, 300k at d = 11, 100k at d = 15. Each point has a
15-minute cap; it is scaled down if it hits the cap, and the cap is logged
and recorded in the JSON (`scaled_down`). The phase-3 oracle ceiling (true
misreads of each discriminator, k <= 3) is computed at every d = 15 point
(the brief's point is d = 15, p = 1e-3, T1 = 50 us) and at the d = 11
fresh-frame point. Sensitivity point: frame = "fresh" (Stim's own
record, X-ancillas mostly |0>) at d = 11, p = 1e-3, T1 = 50 us.

One JSON per point in artifacts/phase4/E2/; existing points are skipped.
Usage: python3 e2_coverage.py [-d 7 11 15] [-e 1e-3 5e-4] [--T1 50 20 100 inf]
                              [--shots N] [--deadline 900]
'''

import argparse
from os import path

import phase4_common as C
from src.trace_readout import QEC_DISCRIMINATORS

SHOTS = {5: 20_000, 7: 1_000_000, 11: 300_000, 15: 100_000}
CHUNK = {5: 2000, 7: 5000, 11: 2000, 15: 1000}


def t1_tag(T1):
    return "inf" if T1 is None else str(T1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[7, 11, 15])
    ap.add_argument("-e", "--error_rates", nargs="*", type=float,
                    default=[1e-3, 5e-4])
    ap.add_argument("--T1", nargs="*", default=["50", "20", "100", "inf"])
    ap.add_argument("--shots", type=int, default=None)
    ap.add_argument("--deadline", type=float, default=900.0)
    ap.add_argument("--oracle_d", nargs="*", type=int, default=[15])
    ap.add_argument("--no_fresh", action="store_true")
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E2"))
    a = ap.parse_args()
    T1s = [None if t == "inf" else int(t) for t in a.T1]
    discs = QEC_DISCRIMINATORS
    jobs = []
    # priority: the oracle point first, then the T1 = 50 slice, then rest
    for T1 in T1s:
        for p in a.error_rates:
            for d in sorted(a.distances, reverse=True):
                jobs.append((d, p, T1, "random"))
    if not a.no_fresh and 11 in a.distances and 1e-3 in a.error_rates:
        jobs.insert(len([j for j in jobs if j[2] == T1s[0]]),
                    (11, 1e-3, 50, "fresh"))
    for d, p, T1, frame in jobs:
        shots = a.shots or SHOTS[d]
        chunk = min(CHUNK[d], shots)
        fn = path.join(a.outdir, f"d={d}_p={p:g}_T1={t1_tag(T1)}"
                       + ("" if frame == "random" else f"_frame={frame}")
                       + ".json")
        oracle = d in a.oracle_d or frame == "fresh"
        C.log(f"E2 point d={d} p={p} T1={T1} frame={frame} shots={shots}"
              f" oracle={oracle}")
        ok = C.guarded(C.run_qec_point, fn, d, p, ("si1000", p, T1, 0.0),
                       discs, shots, chunk, frame=frame, oracle=oracle,
                       deadline_s=a.deadline)
        if ok and path.exists(fn):
            C.log("\n" + C.fmt_point(C.load_json(fn)))


if __name__ == "__main__":
    main()
