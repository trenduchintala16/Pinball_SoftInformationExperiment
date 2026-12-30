'''
Phase 11 runner: one point, one list of designs, every design and MWPM on the same blocks.

  --set gate     G1: the phase 10 single levers (baseline, cap 14, no rescan, team of 8, formula)
  --set pilot    Part A: the three pass styles at cap 14, N = 1 (and at cap 10, for reference)
  --set main     main point: G1 designs again, ladder (B1), leave-one-out (B2), grid (B3), cap 16 reference
  --set point    other points: ladder and leave-one-out
  --single-pass  nr | ss | full: the style chosen in Part A (read from artifacts/phase11/partA_choice.json
                 when not given)
  --conf-every k the two confidence-bit rungs need the true fault record, which is slower to sample; they
                 are decoded on every k-th chunk only (0 = never) and compared with FULL on those chunks.

Per chunk the worker returns sums, small histograms, and for every timing condition the count of every joint
error pattern (bit 0 = MWPM, bit i = design i fails or is over time), so that every paired interval can be
computed afterwards (promatch_combined/summarize.py).

  python promatch_combined/pc_run.py --set main -d 11 -p 0.001 --minutes 90 --workers 46
'''

import argparse
import json
import os
import sys
import time
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C   # noqa: E402
from promatch_combined.pc_common import D, PP   # noqa: E402

CONF = (0.0, 0.85)


def designs(which, sp="nr", conf=True, light=False):
    '''-> (list of Design, list of names that are decoded only on confidence chunks).'''
    L = []
    if which == "gate":
        L = [D("base", "full", 10), D("full_c14", "full", 14), D("nr_c10", "nr", 10),
             D("full_c10_n8", "full", 10, 8), D("full_c10_F", "full", 10, 1, "F")]
        cn = []
        if conf:
            # check of the re-implemented confidence sampler against phase 10 Part F (cap 10, N = 1, table)
            L += [D("base_conf0", "full", 10, 1, "T", 0.0), D("base_conf85", "full", 10, 1, "T", 0.85)]
            cn = ["base_conf0", "base_conf85"]
        return L, cn
    if which == "pilot":
        L = [D("base", "full", 10)]
        for st in ("full", "nr", "ss"):
            L += [D(f"{st}_c14", st, 14), D(f"{st}_c10", st, 10)]
        L.remove(D("full_c10", "full", 10))
        return L, []
    S = "S"
    L += [D("base", "full", 10),                                  # baseline
          D("S_c10", sp, 10),                                     # + single pass
          D("S_c14", sp, 14),                                     # + cap 14
          D("S_c14_n8", sp, 14, 8),                               # + team of 8
          D("FULL", sp, 14, 8, "F"),                              # + formula
          # leave one out of FULL
          D("LOO_pass", "full", 14, 8, "F"),                      # full Promatch instead of single pass
          D("LOO_cap", sp, 10, 8, "F"),                           # cap 10 instead of 14
          D("LOO_team", sp, 14, 1, "F")]                          # one copy instead of 8
    conf_names = []
    if conf:
        L += [D("FULL_conf0", sp, 14, 8, "F", 0.0), D("FULL_conf85", sp, 14, 8, "F", 0.85)]
        conf_names = ["FULL_conf0", "FULL_conf85"]
    if which == "main":
        # single levers on the baseline (G1 again, and the product rule of the combine statement)
        L += [D("full_c14", "full", 14), D("full_c10_n8", "full", 10, 8), D("full_c10_F", "full", 10, 1, "F")]
        if sp != "nr":
            L += [D("nr_c10", "nr", 10)]
        # B3 grid (single pass, formula); cap 14 column and cap 10 N = 8 are already above
        L += [D("G_c10_n1", sp, 10, 1, "F"), D("G_c10_n4", sp, 10, 4, "F"),
              D("G_c12_n1", sp, 12, 1, "F"), D("G_c12_n4", sp, 12, 4, "F"), D("G_c12_n8", sp, 12, 8, "F"),
              D("G_c14_n4", sp, 14, 4, "F"),
              # cap 16: reference that does not fit the timing model
              D("R_c16_n1", sp, 16, 1, "F"), D("R_c16_n8", sp, 16, 8, "F"), D("full_c16", "full", 16),
              # the other pass styles at cap 14, N = 1, to check the pilot's choice on the main blocks
              ] + [D(f"{st}_c14", st, 14) for st in ("nr", "ss") if st != sp]
    seen, out = set(), []
    for x in L:
        if x.name not in seen:
            seen.add(x.name)
            out.append(x)
    return out, conf_names


DETAIL = ("base", "FULL", "S_c14", "ss_c14", "nr_c14", "full_c14", "R_c16_n8", "R_c16_n1", "LOO_cap")


def worker(args):
    d, p, seed, n, which, sp, soft = args
    L, conf_names = designs(which, sp, conf=True)
    if not soft:
        L = [x for x in L if x.name not in conf_names]
    ch = C.Chunk(d, p, seed, n, soft=soft)
    out = {"n": n, "n_soft": n if soft else 0, "h/flags": PP.sparse_hist(ch.nf)}
    masks = {c: ch.mwerr.astype(np.int64) for c in C.CONDS}      # bit 0 = MWPM (never over time)
    names = ["mwpm"]
    for i, dsg in enumerate(L):
        bit = i + 1
        r = ch.decide(dsg)
        names.append(dsg.name)
        masks["none"] |= r["fail"].astype(np.int64) << bit
        for cname, _ in C.CLOCKS:
            masks[cname] |= (r["fail"] | r["ot"][cname]).astype(np.int64) << bit
        for k, v in r["sums"].items():
            out[f"s/{dsg.name}/{k}"] = v
        if dsg.name in DETAIL:
            r0 = r["runs"][0]
            fl = ch.nf.copy()                                   # flags handed to the exact matcher, copy 0
            fl[r["idx"]] = r0.fa
            out[f"h/{dsg.name}/flags_to_matcher_copy0"] = PP.sparse_hist(fl)
            out[f"h/{dsg.name}/cycles_copy0_engaged"] = PP.sparse_hist(r0.cyc)
            out[f"s/{dsg.name}/steps_copy0"] = r0.steps
            if dsg.N > 1:
                out[f"h/{dsg.name}/cycles_slowest_engaged"] = PP.sparse_hist(r["cyc_slowest"])
                fm = ch.nf.copy()
                fm[r["idx"]] = np.max([x.fa for x in r["runs"]], axis=0) if len(r["idx"]) else 0
                out[f"h/{dsg.name}/flags_to_matcher_largest_copy"] = PP.sparse_hist(fm)
                pr = np.zeros(n)
                pr[:] = C.PAIR[np.minimum(ch.nf, 399)] * dsg.N
                if len(r["idx"]):
                    pr[r["idx"]] = np.sum([C.PAIR[x.fa] for x in r["runs"]], axis=0)
                out[f"s/{dsg.name}/pairings_all_copies"] = float(pr.sum())
            for cname, f in C.CLOCKS:
                t = C.block_ns(0, ch.nf, f)
                if len(r["idx"]):
                    t[r["idx"]] = np.max([C.block_ns(x.cyc, x.fa, f) for x in r["runs"]], axis=0)
                t = t[np.isfinite(t)]
                out[f"s/{dsg.name}/ns_sum/{cname}"] = float(np.minimum(t, 1e7).sum())
                out[f"s/{dsg.name}/ns/{cname}_max"] = float(t.max()) if len(t) else 0.0
        if dsg.conf is not None:
            for k, v in ch.extra(dsg.cap, dsg.conf)[1].items():
                out[f"s/{dsg.name}/conf_{k}"] = v
    tag = "soft" if soft else "hard"
    for c in C.CONDS:
        m = masks[c]
        out[f"pat/{tag}/{c}"] = PP.sparse_hist(m[m != 0])
    out["names_" + tag] = names
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True, choices=["gate", "pilot", "main", "point"])
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=30)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=None)
    ap.add_argument("--max-chunks", type=int, default=None)
    ap.add_argument("--single-pass", default=None)
    ap.add_argument("--conf-every", type=int, default=4)
    ap.add_argument("--tag", default=None)
    a = ap.parse_args()
    tag = a.tag or a.set
    os.makedirs(path.join(C.ART, tag), exist_ok=True)
    name = f"d{a.d}_p{a.p:g}"
    fn = path.join(C.ART, tag, name + ".json")
    if path.exists(fn):
        print(tag, name, "exists, skipping")
        return
    sp = a.single_pass
    if sp is None and a.set in ("main", "point"):
        sp = json.load(open(path.join(C.ART, "partA_choice.json")))["chosen_style"]
    sp = sp or "nr"
    chunk = a.chunk or (50_000 if a.d <= 11 else 25_000)
    ce = a.conf_every if a.set in ("main", "point", "gate") else 0
    C.setup(a.d, a.p, soft=ce > 0)          # graph, path table, formula (and fault record) before forking

    def make(i):
        soft = ce > 0 and i % ce == 0
        return (a.d, a.p, PP.stable_seed("P11", tag, a.d, a.p, i), chunk, a.set, sp, soft)

    def wrk_done(acc):
        return sum(PP.pattern_errors(acc[k], 0) for k in ("pat/hard/none", "pat/soft/none") if k in acc) >= a.target

    acc, nch, reason, secs = pool_run(worker, make, a.minutes, a.workers, wrk_done, a.max_chunks)
    L, conf_names = designs(a.set, sp, conf=ce > 0)
    out = {"set": a.set, "tag": tag, "d": a.d, "p": a.p, "shots": int(acc["n"]), "shots_soft": int(acc["n_soft"]),
           "chunk": chunk, "chunks": nch, "stopped_by": reason, "seconds": round(secs, 1),
           "workers": a.workers, "minutes_limit": a.minutes, "single_pass": sp, "conf_every": ce,
           "tolerance": C.TOL, "jitter": C.JITTER,
           "designs": [x._asdict() for x in L], "conf_names": conf_names,
           "names_hard": acc.get("names_hard"), "names_soft": acc.get("names_soft")}
    Z = C.setup(a.d, a.p)
    G = Z["S"].G
    out["graph"] = {"N": int(G.N), "n_edges": int(len(G.eu)), "n_boundary_edges": int(np.isfinite(G.bw).sum()),
                    "max_degree": int(np.diff(G.nptr).max())}
    if "soft_conf" in Z:
        out["share_of_soft_misreads_that_look_confident"] = Z["soft_conf"]
    for k, v in acc.items():
        if k in ("n", "n_soft", "names_hard", "names_soft"):
            continue
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        else:
            out[k] = float(v) if isinstance(v, float) else int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    kind = "hard" if "pat/hard/none" in acc else "soft"
    pat = acc[f"pat/{kind}/none"]
    nm = acc[f"names_{kind}"]
    msg = " ".join(f"{k}={PP.pattern_errors(pat, i)}" for i, k in enumerate(nm))
    print(f"{tag} {name}: {out['shots']:,} blocks ({out['shots_soft']:,} with confidence rungs) in {secs:.0f}s "
          f"({reason}); errors on {kind} chunks: {msg}", flush=True)


def pool_run(worker, make_args, minutes, workers, done_fn, max_chunks):
    '''PP.pool_run with a merge that keeps the design-name lists (strings) out of the sums.'''
    from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
    from multiprocessing import get_context
    t0 = time.time()
    acc = None
    names = {}
    i = 0
    ndone = 0

    def more():
        if time.time() - t0 > minutes * 60:
            return False
        if max_chunks is not None and i >= max_chunks:
            return False
        if acc is not None and done_fn(acc):
            return False
        return True

    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < 2 * workers and more():
                pending.add(ex.submit(worker, make_args(i)))
                i += 1
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                for k in ("names_soft", "names_hard"):
                    if k in r:
                        v = r.pop(k)
                        assert names.setdefault(k, v) == v
                acc = PP.merge(acc, r)
                ndone += 1
            if not more():
                for f in list(pending):
                    if f.cancel():
                        pending.discard(f)
    acc.update(names)
    if time.time() - t0 > minutes * 60:
        reason = "deadline"
    elif max_chunks is not None and i >= max_chunks:
        reason = "max_chunks"
    else:
        reason = "target"
    return acc, ndone, reason, time.time() - t0


if __name__ == "__main__":
    main()
