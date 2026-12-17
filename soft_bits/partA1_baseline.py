"""Phase 9 A1: reproduce the phase 8 hard and full-precision soft MWPM numbers on every data group.
Reruns the phase 8 code (real_soft/partC6_decode.run_group, unchanged, cached phase 8 readout fits, all
shots) and compares with artifacts/phase8/C/C6_decode_<key>.json. One JSON per group in artifacts/phase9/A1/.
The code is deterministic, so the match should be exact; the pass criterion is 3 standard errors.
Usage: partA1_baseline.py [--procs N] [key ...]"""
import os, sys, json, time, traceback
from sb_common import ROOT, ART, atomic_json, log
import partC6_decode as C6
from qec import groups

KEYS = ("hard_circuit", "hard_pairwise", "soft_replace", "soft_combine", "soft_circuit")

if __name__ == "__main__":
    args = sys.argv[1:]; procs = 24
    if "--procs" in args: i = args.index("--procs"); procs = int(args[i + 1]); del args[i:i + 2]
    ok_all = True
    for key in (args or ["s8", "s8r", "ff"]):
        ref = json.load(open(os.path.join(ROOT, "artifacts/phase8/C", f"C6_decode_{key}.json")))
        for name, R in groups(key):
            if key == "ff" and R < 4: continue
            fn = os.path.join(ART, "A1", f"{key}_{name}.json")
            if os.path.exists(fn):
                r = json.load(open(fn)); log("skip", key, name, "match" if r["match"] else "MISMATCH"); ok_all &= r["match"]; continue
            t0 = time.time()
            try:
                r = C6.run_group(key, name, None, procs)
            except Exception:
                traceback.print_exc(); atomic_json(fn + ".error", {"error": traceback.format_exc()}); ok_all = False; continue
            p8 = ref[name]; cmp = {}
            for k in KEYS:
                d = r[k][0] - p8[k][0]; se = (r[k][1] ** 2 + p8[k][1] ** 2) ** 0.5
                cmp[k] = {"phase9": r[k][0], "phase8": p8[k][0], "diff": d, "se": r[k][1], "within_3se": abs(d) <= 3 * se}
            match = all(c["within_3se"] for c in cmp.values()); ok_all &= match
            atomic_json(fn, {"key": key, "group": name, "rounds": R, "shots": r["shots"], "compare": cmp, "match": match,
                             "max_abs_diff": max(abs(c["diff"]) for c in cmp.values()), "runtime_s": round(time.time() - t0, 1), "procs": procs})
            log(key, name, R, "match" if match else "MISMATCH", {k: (round(c["phase9"], 4), round(c["diff"], 5)) for k, c in cmp.items()}, f"{time.time() - t0:.0f}s")
    log("A1 ALL MATCH" if ok_all else "A1 MISMATCH: STOP")
    sys.exit(0 if ok_all else 2)
