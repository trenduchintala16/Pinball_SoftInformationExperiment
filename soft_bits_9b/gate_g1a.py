"""Gate G1a: on the phase 9 seeds, the new worker at q = 0.5% must give the same per-shot outcomes as the
phase 9 worker (soft_bits/partB.worker) for hard, full-precision soft and 1-bit soft decoding, for each f.
Also compares the forwarded-window flag at d = 7 (--d 7). Writes artifacts/phase9b/gates/G1a_d=<d>.json."""
import os, sys, json, argparse
import numpy as np
import sweep9b as S
B = S.B
ap = argparse.ArgumentParser(); ap.add_argument("--d", type=int, default=5); ap.add_argument("--chunks", type=int, default=20)
ap.add_argument("--n", type=int, default=5000); ap.add_argument("--workers", type=int, default=20); a = ap.parse_args()
FS = [0.0, 0.5, 0.85]; d = a.d

def new_job(i):
    _, c = S.worker({"i": i, "n": a.n, "seed": B.seed_for(d, i), "return_cols": True}); return c
def old_job(i):
    return B.worker({"i": i, "n": a.n, "seed": B.seed_for(d, i), "control": False, "phi": 1.0})[1]

from multiprocessing import get_context
ctx = get_context("fork"); idx = list(range(a.chunks)); out = {"d": d, "chunks": a.chunks, "shots": a.chunks * a.n, "per_f": {}}
S.setup(d, 0.005, FS)
with ctx.Pool(a.workers) as p: new = p.map(new_job, idx)
ok = True
for fi, f in enumerate(FS):
    info9 = B.setup(d, f"gauss_f{f:g}", "mi")
    assert info9["pbar"] == S._G["infos"][fi]["pbar"] and info9["quantizers"]["q1"] == S._G["infos"][fi]["quantizers"]["q1"]
    with ctx.Pool(a.workers) as p: old = p.map(old_job, idx)
    bit = {c: k for k, c in enumerate(B.COLS)}; r = {"n_errors_phase9_worker": {}, "n_errors_new_worker": {}, "identical_sets": {}}
    for nm9, nm in (("H", "H"), ("S_full", f"S_full|{f:g}"), ("S_q1", f"S_q1|{f:g}")) + ((("fwd_up", "fwd"),) if d == 7 else ()):
        same = True; n9 = nn = 0
        for o, c in zip(old, new):
            col = c["_cols"][nm]
            if nm9 == "fwd_up":
                same &= int(col.sum()) == o["n_fwd_up"]; n9 += o["n_fwd_up"]; nn += int(col.sum())
            else:
                k9 = int(((o["rows"] >> bit[nm9]) & 1).sum()); n9 += k9; nn += int(col.sum()); same &= k9 == int(col.sum())
        r["n_errors_phase9_worker"][nm9] = n9; r["n_errors_new_worker"][nm9] = nn; r["identical_sets"][nm9] = bool(same)
    # row-level check: the multiset of (H, S_full, S_q1) patterns over shots with any of the three set
    pat_same = True
    for o, c in zip(old, new):
        m9 = ((o["rows"] >> bit["H"]) & 1) | (((o["rows"] >> bit["S_full"]) & 1) << 1) | (((o["rows"] >> bit["S_q1"]) & 1) << 2)
        mn = c["_cols"]["H"].astype(int) | (c["_cols"][f"S_full|{f:g}"].astype(int) << 1) | (c["_cols"][f"S_q1|{f:g}"].astype(int) << 2)
        pat_same &= (np.bincount(m9[m9 > 0], minlength=8) == np.bincount(mn[mn > 0], minlength=8)).all()
    r["identical_joint_patterns_per_chunk"] = bool(pat_same); r["x_misreads_equal"] = bool(all(o["x_misreads"] == c["x_misreads"] for o, c in zip(old, new)))
    ok &= pat_same and all(r["identical_sets"].values()) and r["x_misreads_equal"]; out["per_f"][f"{f:g}"] = r
    print(f, r, flush=True)
out["pass"] = bool(ok)
S.atomic_json(os.path.join(S.ART, "gates", f"G1a_d={d}.json"), out); print("G1a", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 2)
