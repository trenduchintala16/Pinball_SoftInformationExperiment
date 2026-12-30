'''
Phase 11 gate G2: with the cap never reached, the result equals MWPM exactly.

For every point and every pass style (also a perturbed copy and the formula key) Promatch is run with a cap
of one million on every block, the exact matcher takes all the flags, and outcome and total weight are
compared with MWPM block by block. Also checked: a design with that cap going through the phase 11 pipeline
(Chunk.decide) fails exactly where MWPM fails, at every clock where the block is not over time.

  python promatch_combined/pc_gates.py
'''
import json
import os
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C   # noqa: E402
from promatch_combined.pc_common import D, PP   # noqa: E402

POINTS = ((11, 1e-3, 200000), (9, 1e-3, 200000), (13, 1e-3, 100000), (11, 7e-4, 200000), (11, 5e-4, 200000))
out = {}
ok = True
for d, p, n in POINTS:
    ch = C.Chunk(d, p, PP.stable_seed("P11", "G2", d, p), n)
    core = ch.core
    res = {"blocks": n, "mwpm_errors": int(ch.mwerr.sum()), "runs": {}}
    for style in ("full", "nr", "ss"):
        for label, kw, key in (("plain", {}, "group"), ("perturbed copy 3", {"jitter_eps": C.JITTER, "jitter_seed": 3}, "group"),
                               ("formula", {}, "est")):
            core.set_key(key)
            r = core.run(ch.fptr, ch.fidx, cap=10**6, **C.STYLE_KW[style], **kw)
            core.set_key("group")
            pred, wt = core.finish(r)
            v = {"outcomes_different_from_mwpm": int((pred != ch.mw).sum()),
                 "weights_different_from_mwpm_tol_1e-4": int((np.abs(wt - ch.mww) > C.TOL).sum()),
                 "weights_different_from_mwpm_tol_1e-9": int((np.abs(wt - ch.mww) > 1e-9).sum()),
                 "matches_made_by_promatch": int(r["steps"].sum()), "cycles": int(r["cycles"].sum())}
            v["pass"] = v["outcomes_different_from_mwpm"] == 0 and v["weights_different_from_mwpm_tol_1e-4"] == 0 \
                and v["matches_made_by_promatch"] == 0
            ok &= v["pass"]
            res["runs"][f"{style}, {label}"] = v
    r = ch.decide(D("inf", "nr", 10**6, 8, "F"))
    res["pipeline_design_fails_exactly_where_mwpm_fails"] = bool((r["fail"] == ch.mwerr).all())
    ok &= res["pipeline_design_fails_exactly_where_mwpm_fails"]
    out[f"d{d}_p{p:g}"] = res
    print(f"G2 d={d} p={p:g}: {n} blocks, all runs pass: {all(v['pass'] for v in res['runs'].values())}, "
          f"pipeline: {res['pipeline_design_fails_exactly_where_mwpm_fails']}", flush=True)
out["G2_pass"] = bool(ok)
os.makedirs(path.join(C.ART, "gates"), exist_ok=True)
with open(path.join(C.ART, "gates", "g2.json"), "w") as f:
    json.dump(out, f, indent=1)
print("G2 pass:", ok)
