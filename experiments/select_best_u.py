'''
Pick the "best U" configuration for D3-D5 from D2's own data
(pre-registered in docs/phase3_preregistration.md):

  safety constraint: at d = 7, p = 1e-3, f_hard = 0.6, the U config's
      wrong-window count must not exceed upstream Pinball's on the same
      (paired) samples. Counts are pooled over the D2 d = 7 point and the
      D2x 5 M-shot d = 7 supplement when present.
  objective: maximum coverage at d = 11, p = 1e-3, f_hard = 0.6 (the D3
      operating point); if d = 11 is missing, coverage at d = 7.
  ties (coverage equal to 1e-9): smaller k_max, then larger u_threshold,
      then tiebreak "none", then use_R False.

If no D2 data exist, the pre-registered fallback
(u=0.01, k_max=2, use_R=True, tiebreak="none") is returned, flagged.
Writes artifacts/phase3/best_u.json.
'''

import sys
from os import path

import phase3_common as C

FALLBACK = {"u_threshold": 0.01, "k_max": 2, "use_R": True,
            "tiebreak": "none"}
KEYS = ("use_R", "u_threshold", "k_max", "tiebreak")


def _load(dirname, d, p, fh):
    fn = path.join(C.ART, dirname, f"d={d}_e={p:.4f}_fh={fh}.json")
    return C.load_json(fn) if path.exists(fn) else None


def select(write=True):
    p, fh = 0.001, 0.6
    safety = [x for x in (_load("unknown_sweep", 7, p, fh),
                          _load("unknown_sweep_d7x", 7, p, fh)) if x]
    if not safety:
        best = dict(FALLBACK, source="fallback (no D2 d=7 data)")
        if write:
            C.atomic_write_json(path.join(C.ART, "best_u.json"), best)
        return best
    up_wrong = sum(x["upstream"]["n_wrong"] for x in safety)
    n_safety = sum(x["num_shots"] for x in safety)
    wrong = {}
    for x in safety:
        for r in x["U"]:
            key = tuple(r[k] for k in KEYS)
            wrong[key] = wrong.get(key, 0) + r["n_wrong"]
    obj = _load("unknown_sweep", 11, p, fh)
    obj_src = "d=11"
    if obj is None:
        obj, obj_src = safety[0], "d=7"
    cov = {tuple(r[k] for k in KEYS): r["coverage_pct"] for r in obj["U"]}
    feasible = [k for k in cov if k in wrong and wrong[k] <= up_wrong]
    if not feasible:
        best = dict(FALLBACK, source="fallback (no config met the d=7 "
                    "safety constraint)")
    else:
        def rank(k):
            useR, u, kmax, tb = k
            return (round(cov[k], 9), -kmax, u, tb == "none", not useR)
        kbest = max(feasible, key=rank)
        best = dict(zip(KEYS, kbest))
        best.update({
            "source": f"D2 (objective coverage at {obj_src}, p=1e-3, "
            f"f_hard=0.6; safety pooled d=7 over {n_safety} shots)",
            "coverage_pct_objective": cov[kbest],
            "n_wrong_d7": wrong[kbest], "n_wrong_d7_upstream": up_wrong,
            "n_feasible": len(feasible), "n_configs": len(cov)})
    if write:
        C.atomic_write_json(path.join(C.ART, "best_u.json"), best)
    return best


def load_or_select():
    fn = path.join(C.ART, "best_u.json")
    if path.exists(fn):
        return C.load_json(fn)
    return select()


if __name__ == "__main__":
    b = select()
    C.log(f"best U: {b}")
    sys.exit(0)
