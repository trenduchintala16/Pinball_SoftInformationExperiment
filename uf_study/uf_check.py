'''
Phase 12 self-checks of the compiled decoder (not a gate of the prompt; run before the gates).

  1. literal mesh: a slow Python model that updates every edge in every unit step and recomputes the clusters
     from the fused edges from scratch must give the same clusters and the same number of steps as the
     compiled decoder (which skips idle steps), for both growth orders and several edge-length sets.
  2. tables: exact matching inside clusters with the one- and two-flag tables must equal PyMatching called on
     every cluster.
  3. every peeling correction reproduces the flags.

  python uf_study/uf_check.py -d 7 -p 0.001 --blocks 3000
'''

import argparse
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from uf_study import uf_core as U   # noqa: E402


def naive(uf, ln, flags, mode):
    '''-> (set of frozensets of flags, unit steps).'''
    G = uf.G
    N, EI = uf.N, uf.EI
    eu = np.concatenate([G.eu, uf.bn]).astype(np.int64)
    ev = np.concatenate([G.ev, N + np.arange(uf.NB)]).astype(np.int64)
    E = len(eu)
    occ = np.zeros(N + uf.NB, bool)
    isflag = np.zeros(N, bool)
    occ[flags] = True
    isflag[flags] = True
    grow = np.zeros(E, np.int64)
    fused = np.zeros(E, bool)
    steps = 0
    while True:
        parent = np.arange(N)

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        for e in np.flatnonzero(fused[:EI]):
            a, b = find(eu[e]), find(ev[e])
            if a != b:
                parent[max(a, b)] = min(a, b)
        root = np.array([find(v) if occ[v] else -1 for v in range(N)])
        info = {}
        for v in np.flatnonzero(occ[:N]):
            r = root[v]
            x = info.setdefault(r, [0, False, 0, v])
            x[0] += isflag[v]
            x[2] += 1
        for e in np.flatnonzero(fused[EI:]) + EI:
            info[root[eu[e]]][1] = True
        growing = [r for r, x in info.items() if x[0] % 2 == 1 and not x[1]]
        if not growing:
            break
        if mode == "b":
            growing = [min(growing, key=lambda r: (info[r][2], info[r][3]))]
        if mode == "c":
            smin = min(info[r][2] for r in growing)
            growing = [r for r in growing if info[r][2] == smin]
        gv = np.zeros(N + uf.NB, bool)
        gv[:N] = np.isin(root, growing) & occ[:N]
        rate = gv[eu].astype(np.int64) + gv[ev]
        grow[~fused] += rate[~fused]
        steps += 1
        done = (~fused) & (grow >= ln)
        fused |= done
        occ[eu[done]] = True
        occ[ev[done]] = True
    parts = {}
    for f in flags:
        parts.setdefault(root[f], []).append(int(f))
    return {frozenset(x) for x in parts.values()}, steps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, default=7)
    ap.add_argument("-p", type=float, default=0.001)
    ap.add_argument("--blocks", type=int, default=2000)
    ap.add_argument("--naive-blocks", type=int, default=400)
    a = ap.parse_args()
    Z = U.setup(a.d, a.p)
    uf = Z["uf"]
    flags, obs, mw, fptr, fidx = U.sample_chunk(Z, 12345, a.blocks)
    n = a.blocks
    rng = np.random.default_rng(1)
    sets = {"eq": None, "q2": None, "q4": None, "random 1..9": rng.integers(1, 10, uf.E)}
    ok = True
    for order in ("a", "b", "c"):
        for lname, ov in sets.items():
            ln = uf.len[lname] if ov is None else ov
            o = uf.decode(fptr, fidx, order, "eq" if ov is not None else lname, match=True, use_tables=False,
                          len_override=ov, per_block=True)
            rb, rp, rf = o["rows"][:3]
            bad = 0
            for b in range(min(n, a.naive_blocks)):
                fl = fidx[fptr[b]:fptr[b + 1]]
                want, st = naive(uf, ln, fl, order)
                rows = np.flatnonzero(rb == b)
                got = {frozenset(int(x) for x in rf[rp[r]:rp[r + 1]]) for r in rows}
                if want != got or st != o["steps"][b]:
                    bad += 1
            # tables against PyMatching on every cluster
            direct, k1 = uf.finish_match([o], n)
            o2 = uf.decode(fptr, fidx, order, "eq" if ov is not None else lname, match=True, use_tables=True,
                           len_override=ov)
            tab, k2 = uf.finish_match([o2], n)
            dif = int((direct[0] != tab[0]).sum())
            print(f"d={a.d} order {order} lengths {lname}: literal mesh differs on {bad} of "
                  f"{min(n, a.naive_blocks)} blocks; tables differ from PyMatching on every cluster on {dif} of {n} "
                  f"blocks ({k1} rows against {k2}); invalid corrections {o['invalid']}; errors peel "
                  f"{int((o['peel'] != obs).sum())} match {int((tab[0] != obs).sum())} mwpm {int((mw != obs).sum())}",
                  flush=True)
            ok &= bad == 0 and dif == 0 and o["invalid"] == 0
    print("ALL OK" if ok else "FAILED")


if __name__ == "__main__":
    main()
