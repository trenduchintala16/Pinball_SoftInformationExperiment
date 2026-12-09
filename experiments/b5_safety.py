'''
Phase 4b, B5: safety at matched false-alarm rate. d = 11, p = 1e-3,
T1 = 50 us. Discriminators D0, D3K8, D2, each at its "best matched FPR":
the FPR in {1e-4, 1e-3, 1e-2} (rule R) that maximized coverage at the B4
point d = 11, T1 = 50 us subject to true-rescue fraction >= 90% (if none
reaches 90%, the FPR with the highest true-rescue fraction, labelled).
20M shots or 1.5 h, whichever comes first; paired samples; checkpointed
every 5 min; resumable. MWPM runs on the same detectors so that each wrong
rescued window can be compared with what the slow decoder would have done
had the window been forwarded.

Usage: python3 b5_safety.py [--shots 20000000] [--deadline 5400]
'''
import argparse
from os import path

import phase4b_common as B


def best_fpr(b4_point, disc, min_true=0.90):
    '''(fpr, meets_90, table) by the pre-registered rule.'''
    rows = [e for e in b4_point["per_config"].values()
            if e["disc"] == disc and e["rule"] == "R"]
    good = [e for e in rows if e["rescue_true_frac"] is not None
            and e["rescue_true_frac"] >= min_true]
    tab = {f"{e['fpr_target']:g}": {"coverage_pct": e["coverage_pct"],
                                    "true_frac": e["rescue_true_frac"]}
           for e in rows}
    if good:
        b = max(good, key=lambda e: e["coverage_pct"])
        return b["fpr_target"], True, tab
    b = max(rows, key=lambda e: e["rescue_true_frac"] or 0.0)
    return b["fpr_target"], False, tab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots", type=int, default=20_000_000)
    ap.add_argument("--deadline", type=float, default=5400.0)
    ap.add_argument("-d", type=int, default=11)
    ap.add_argument("--T1", type=int, default=50)
    ap.add_argument("--b4", default=None)
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B5"))
    a = ap.parse_args()
    p = 1e-3
    b4fn = a.b4 or path.join(B.ART, "B4", f"d={a.d}_p={p:g}_T1={a.T1}.json")
    b4 = B.load_json(b4fn)
    key = B.t1_key(p, a.T1)
    lib = B.get_lib(key)
    cfgs, sel = [], {}
    for k in B.MAIN3:
        f, ok, tab = best_fpr(b4, k)
        sel[k] = {"fpr": f, "meets_true_frac_90": ok, "b4_table": tab}
        c, _ = B.make_configs(lib, (k,), (f,))
        cfgs += c
        B.log(f"B5 {k}: matched FPR {f:g} (true-rescue >= 90%: {ok}) {tab}")
    fn = path.join(a.outdir, f"d={a.d}_p={p:g}_T1={a.T1}.json")
    B.guarded(B.run_point, fn, a.d, p, key, B.MAIN3, cfgs, a.shots,
              chunk=5000, mwpm=True, deadline_s=a.deadline, seed_tag="B5",
              extra={"selection": sel, "selection_source": b4fn})
    if path.exists(fn):
        B.log("\n" + B.fmt_point(B.load_json(fn)))


if __name__ == "__main__":
    main()
