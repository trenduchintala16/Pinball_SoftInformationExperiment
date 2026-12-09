#!/usr/bin/env python3
'''
Phase 5 summary. Idempotent; works on whatever artifacts exist.

  python3 summarize_phase5.py

Reads artifacts/phase5/<exp>/*.json, writes
  artifacts/phase5/SUMMARY.md          tables (auto-generated)
  artifacts/phase5/summary.json        headline numbers + decision rule
  artifacts/phase5/plots/*.png
and replaces the "Phase 5" section of RESULTS.md (between the PHASE5
markers) with docs/phase5_assessment.md (hand-written, if present)
followed by the tables.
'''

import json
import os
import sys
from os import path

import numpy as np

REPO = path.dirname(path.abspath(__file__))
sys.path.insert(0, path.join(REPO, "experiments"))
sys.path.insert(0, REPO)

import phase5_common as P                                   # noqa: E402
from src.local_decoder import brute_ops, n_assignments, \
    table_lookups                                           # noqa: E402

ART = P.ART
PLOTS = path.join(ART, "plots")
KS, GS, MS, LINKS = P.KS, P.GS, P.MS, P.LINKS
STRICT = ["none", "g", "g/2"]
BEGIN, END = "<!-- PHASE5:BEGIN -->", "<!-- PHASE5:END -->"
SYN = "`[syn f=0.6]`"
MISSING = []


def pct(x, nd=1):
    return "n/a" if x is None or not np.isfinite(x) else f"{100 * x:.{nd}f}%"


def sci(x):
    return "n/a" if x is None or not np.isfinite(x) else f"{x:.2e}"


def red(x):
    return "nothing forwarded" if not np.isfinite(x) or x > 1e4 \
        else f"{x:.2f}x"


def table(head, rows):
    out = ["| " + " | ".join(head) + " |",
           "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def pts(exp, ds=P.GRID_D, ps=P.GRID_P):
    out = []
    for d in ds:
        for p in ps:
            j = P.load_point(exp, d, p)
            if j is None:
                MISSING.append(f"{exp} d={d} p={p}")
            else:
                out.append(j)
    return out


def dp(j):
    return f"{j['distance']}", f"{j['error_rate']:g}"


def hist_mean(h):
    h = np.asarray(h, float)
    return float((h * np.arange(len(h))).sum() / max(1.0, h.sum()))


def hist_q(h, q):
    h = np.asarray(h, float)
    if h.sum() == 0:
        return float("nan")
    return int(np.searchsorted(np.cumsum(h) / h.sum(), q))


# ---------------------------------------------------------------- D1 ----

def d1(S):
    J = pts("D1")
    if not J:
        return "## D1. Cluster census\n\nNo results.\n"
    out = ["## D1. Cluster census (`experiments/phase5_run.py D1`)\n",
           "Residual flags of forwarded windows, clustered at hop <= "
           "g_link. Definitions: `docs/cluster_definitions.md`.\n"]
    for t, lab in (("up", "Upstream residual"),
                   ("syn", f"Residual after Pinball + R {SYN}")):
        rows = []
        for j in J:
            c, n = j["c"], j["num_shots"]
            for L in LINKS:
                q = f"{t}/L{L}/"
                nf = int(c[f"{t}/n_fwd"])
                fl = c[q + "flags_sizebin"] / max(1, c[q + "n_flags"])
                le4 = float(fl[:3].sum())
                if j["distance"] == 15 and j["error_rate"] == 1e-3:
                    S[f"d15_flags_le4_{t}_L{L}"] = le4
                    S[f"d15_fwd_{t}"] = nf / n
                    S[f"d15_clusters_per_fwd_{t}_L{L}"] = \
                        int(c[q + "n_clusters"]) / max(1, nf)
                rows.append([*dp(j), L, f"{n:,}", pct(nf / n, 2),
                             f"{int(c[q + 'n_flags']) / max(1, nf):.2f}",
                             f"{int(c[q + 'n_clusters']) / max(1, nf):.2f}",
                             *[pct(x) for x in fl], pct(le4)])
        out += [f"**{lab}: flags per size class.**\n",
                table(["d", "p", "g_link", "shots", "forwarded",
                       "flags / fwd window", "clusters / fwd window",
                       "flags in size 1", "2", "3-4", "5-8", ">8",
                       "in <= 4"], rows), ""]
    rows = []
    for j in J:
        c = j["c"]
        q = "up/L2/"
        nc = max(1, int(c[q + "n_clusters"]))
        ho = c[q + "hist_dother"]
        multi = ho[:33].sum()
        rows.append([*dp(j), f"{hist_mean(c[q + 'hist_size']):.2f}",
                     f"{hist_mean(c[q + 'hist_text']):.2f}",
                     f"{hist_mean(c[q + 'hist_sext']):.2f}",
                     f"{hist_mean(c[q + 'hist_diam']):.2f}",
                     pct(ho[33] / nc),
                     hist_q(ho[:33], 0.5) if multi else "n/a",
                     f"{hist_mean(c[q + 'hist_dbdry']):.2f}",
                     pct(c[q + "hist_dbdry"][:3].sum() / nc),
                     pct(c[q + "hist_tedge"][0] / nc),
                     pct(c[q + "hist_tedge"][:2].sum() / nc)])
    out += ["**Per cluster (upstream residual, g_link = 2).** Extents in "
            "rounds / lattice steps / hops.\n",
            table(["d", "p", "mean flags", "mean time extent",
                   "mean spatial extent", "mean diameter",
                   "only cluster in window",
                   "median hop to nearest other cluster",
                   "mean hop to boundary", "within 2 of boundary",
                   "touches first/last round", "within 1 round of it"],
                  rows), ""]
    rows = []
    for j in J:
        c = j["c"]
        q = "up/L2/"
        nc = max(1, int(c[q + "n_clusters"]))
        rows.append([*dp(j),
                     *[pct(c[q + "iso_other"][i] / nc) for i in range(4)],
                     *[pct(c[q + "time_edge"][i] / nc) for i in range(4)],
                     *[pct(c[q + "iso_full"][i] / nc) for i in range(4)]])
    out += ["**Share of clusters that are g-isolated (upstream residual, "
            "g_link = 2).** \"Far from other flags\" is d_other > g alone; "
            "\"isolated\" also requires not being a time-edge cluster.\n",
            table(["d", "p"] + [f"far from other flags, g={g}" for g in GS]
                  + [f"time-edge, g={g}" for g in GS]
                  + [f"isolated, g={g}" for g in GS], rows), ""]
    for t, lab in (("up", "upstream residual"), ("syn", SYN)):
        rows = []
        for j in J:
            c = j["c"]
            nf = max(1, int(c[f"{t}/n_fwd"]))
            ce = c[f"{t}/L2/ceiling"] / nf            # [te, g, k]
            if j["distance"] == 15 and j["error_rate"] == 1e-3:
                S[f"d15_ceiling_k4_g3_{t}"] = float(ce[0, 1, 1])
                S[f"d15_ceiling_k4_g3_teoff_{t}"] = float(ce[1, 1, 1])
            rows.append([*dp(j), pct(ce[0, 0, 1]), pct(ce[0, 0, 3]),
                         pct(ce[0, 1, 1]), pct(ce[0, 1, 3]),
                         pct(ce[0, 2, 3]), pct(ce[0, 3, 3]),
                         pct(ce[1, 0, 3]), pct(ce[1, 1, 1]),
                         pct(ce[1, 1, 3]), pct(ce[1, 2, 3]),
                         pct(ce[1, 3, 3])])
        out += [f"**Structural ceiling for LocalDecode ({lab}):** share of "
                "forwarded windows in which every cluster is g-isolated "
                "with at most k flags. `te=off` ignores the time-edge "
                "rule (isolated windows only).\n",
                table(["d", "p", "k=4,g=2", "k=8,g=2", "k=4,g=3",
                       "k=8,g=3", "k=8,g=4", "k=8,g=6", "te=off k=8,g=2",
                       "te=off k=4,g=3", "te=off k=8,g=3",
                       "te=off k=8,g=4", "te=off k=8,g=6"], rows), ""]
    j = P.load_point("D1", 15, 1e-3)
    if j is not None:
        c = j["c"]
        nf = max(1, int(c["up/n_fwd"]))
        ce = c["up/L2/ceiling"] / nf
        rows = [[f"k = {k}"] + [f"{pct(ce[0, gi, ki])} / "
                                f"{pct(ce[1, gi, ki])}"
                                for gi in range(4)]
                for ki, k in enumerate(KS)]
        out += ["**Ceiling grid at d = 15, p = 1e-3 (upstream residual), "
                "time-edge rule on / off.**\n",
                table([""] + [f"g = {g}" for g in GS], rows), "",
                "Why windows miss the ceiling at d = 15, p = 1e-3 (share "
                "of forwarded windows with at least one such cluster): "
                + "; ".join(f"time-edge cluster at g={g}: "
                            f"{pct(c['up/L2/win_time_edge'][i] / nf)}"
                            for i, g in enumerate(GS)) + ". "
                + "; ".join(f"cluster within g={g} of another: "
                            f"{pct(c['up/L2/win_not_iso'][i] / nf)}"
                            for i, g in enumerate(GS)) + ". "
                + "; ".join(f"cluster over k={k}: "
                            f"{pct(c['up/L2/win_big'][i] / nf)}"
                            for i, k in enumerate(KS)) + ".", ""]
    out += ["![flags by cluster size](artifacts/phase5/plots/"
            "d1_flags_by_size.png)", ""]
    return "\n".join(out)


# ---------------------------------------------------------------- D2 ----

def d2(S):
    J = pts("D2")
    if not J:
        return "## D2. Partial forwarding\n\nNo results.\n"
    out = ["## D2. Partial forwarding (`experiments/phase5_run.py D2`)\n",
           "Every cluster is forwarded alone (flags plus margin m) and "
           "decoded independently at room temperature; Pinball's own "
           "corrections are kept. Data ratio = bits sent / bits upstream "
           "sends (whole window for every forwarded window). The margin "
           "does not change the outcome (the margin bits are zeros of the "
           "residual), only the data and the containment of the matched "
           "paths.\n"]
    for t, lab in (("up", "Upstream residual (baseline: upstream + MWPM)"),
                   ("syn", f"{SYN} residual (baseline: Pinball + R + "
                           "MWPM)")):
        rows, rows2 = [], []
        for j in J:
            c, n, N, A = j["c"], j["num_shots"], j["window_bits"], \
                j["addr_bits"]
            q = f"{t}/pf/"
            nf = max(1, int(c[f"{t}/n_fwd"]))
            up_bits = nf * N
            r, ra = c[q + "bits"] / up_bits, c[q + "bits_addr"] / up_bits
            fl = int(c[q + "n_flags"]) * A / up_bits
            cont = c[q + "contained"] / np.maximum(1, c[q + "n_regions"]
                                                   )[:, None]
            if j["distance"] == 15 and j["error_rate"] == 1e-3:
                S[f"d15_pf_ratio_m1_addr_{t}"] = float(ra[0, 1])
                S[f"d15_pf_ratio_flaglist_{t}"] = float(fl)
                S[f"d15_pf_changed_{t}"] = float(
                    c[q + "changed_vs_whole"][0] / nf)
            rows.append([*dp(j), pct(r[0, 0], 2), pct(ra[0, 0], 2),
                         pct(r[0, 1], 2), pct(ra[0, 1], 2), pct(r[0, 2], 2),
                         pct(ra[0, 2], 2), pct(ra[1, 1], 2), pct(fl, 2),
                         pct(cont[0, 0]), pct(cont[0, 1]),
                         pct(cont[0, 2])])
            b, cc = (int(x) for x in c[q + "disc_base"][0])
            jb, jc = (int(x) for x in c[q + "joint_disc_base"])
            b3, c3 = (int(x) for x in c[q + "disc_base"][1])
            rows2.append([*dp(j), sci(int(c[f"{t}/err_mwpm"]) / n),
                          sci(int(c[f"{t}/err_base"]) / n),
                          sci(int(c[q + "err"][0]) / n),
                          sci(int(c[q + "err"][1]) / n),
                          sci(int(c[q + "err_joint"]) / n),
                          f"{b} / {cc}", f"{P.sign_test(b, cc):.1e}",
                          f"{b3} / {c3}", f"{jb} / {jc}",
                          pct(c[q + "changed_vs_whole"][0] / nf, 2),
                          pct(c[q + "changed_vs_joint"][0] / nf, 2)])
        out += [f"**{lab}: data sent.** g_link = 2 unless stated. "
                "\"+addr\" adds one address per region. \"Flag list\" = "
                "one address per residual flag, nothing else.\n",
                table(["d", "p", "m=0", "m=0 +addr", "m=1", "m=1 +addr",
                       "m=2", "m=2 +addr", "g_link=3, m=1 +addr",
                       "flag list", "paths contained, m=0", "m=1", "m=2"],
                      rows), "",
                f"**{lab}: end-to-end logical error rate, paired.** "
                "\"Joint residual\" = Pinball's corrections plus ONE MWPM "
                "decode of the whole residual (reference). Discordant "
                "counts are (variant wrong, baseline right) / (variant "
                "right, baseline wrong).\n",
                table(["d", "p", "full MWPM", "baseline + MWPM",
                       "partial fwd (g_link=2)", "partial fwd (g_link=3)",
                       "joint residual", "PF vs baseline b / c",
                       "sign-test p", "g_link=3 b / c",
                       "joint vs baseline b / c",
                       "fwd windows where PF changes the outcome",
                       "... where PF differs from joint residual"],
                      rows2), ""]
    out += ["![partial forwarding](artifacts/phase5/plots/"
            "d2_partial_forward.png)", ""]
    return "\n".join(out)


# ---------------------------------------------------------------- D3 ----

def d3(S):
    J = pts("D3")
    if not J:
        return "## D3. Local exact decoding\n\nNo results.\n"
    out = ["## D3. Local exact decoding (`experiments/phase5_run.py D3`)\n",
           "LocalDecode(k, g): a window is resolved if every residual "
           "cluster has at most k flags, is g-isolated and is not a "
           "time-edge cluster; otherwise the whole window is forwarded. "
           "*New wrong (gross)* = newly resolved windows with the wrong "
           "outcome. *b* = of those, windows the baseline (+ MWPM) gets "
           "right; *c* = newly resolved windows that are right where the "
           "baseline is wrong.\n"]
    for t, lab in (("up", "Upstream residual"), ("syn", SYN)):
        rows = []
        for j in J:
            T = P.ld_table(j, t)
            n = T["n"]
            for (k, g) in ((4, 2), (8, 2), (4, 3), (8, 3), (8, 4), (8, 6)):
                ki, gi = KS.index(k), GS.index(g)
                ix = (ki, gi, 0, 0)
                if j["distance"] == 15 and j["error_rate"] == 1e-3:
                    S[f"d15_ld_gain_k{k}_g{g}_{t}"] = float(T["gain"][ix])
                    S[f"d15_ld_red_k{k}_g{g}_{t}"] = float(
                        T["traffic_reduction"][ix])
                if j["distance"] == 7 and j["error_rate"] == 1e-3:
                    S[f"d7_ld_b_k{k}_g{g}_{t}"] = int(T["b"][ix])
                    S[f"d7_ld_c_k{k}_g{g}_{t}"] = int(T["c"][ix])
                    S[f"d7_ld_n_{t}"] = n
                b, c_ = int(T["b"][ix]), int(T["c"][ix])
                rows.append([*dp(j), k, g, pct(T["base_cov"], 2),
                             pct(T["cov"][ix], 2),
                             f"+{100 * T['gain'][ix]:.2f} pp",
                             pct(T["fwd_frac"][ix], 2),
                             red(T["traffic_reduction"][ix]),
                             T["base_wrong"], int(T["wrong_new"][ix]),
                             f"{b} / {c_}", f"{P.sign_test(b, c_):.1e}",
                             pct(T["agree_mwpm"][ix], 3)
                             if T["res_new"][ix] else "n/a",
                             pct(T["agree_joint"][ix], 3)
                             if T["res_new"][ix] else "n/a"])
        out += [f"**{lab}: non-strict, time-edge rule on.**\n",
                table(["d", "p", "k", "g", "baseline coverage", "coverage",
                       "gain", "forwarded", "traffic reduction",
                       "baseline wrong", "new wrong (gross)", "b / c",
                       "sign-test p", "agrees with full MWPM",
                       "agrees with joint residual"], rows), ""]
    # strict variants and locality violations, d = 15 and d = 7 at p = 1e-3
    rows = []
    for j in J:
        if j["error_rate"] != 1e-3:
            continue
        T = P.ld_table(j, "up")
        for (k, g) in ((8, 2), (8, 3), (8, 4)):
            ki, gi = KS.index(k), GS.index(g)
            r = [*dp(j), k, g]
            for si in range(3):
                ix = (ki, gi, si, 0)
                r += [f"+{100 * T['gain'][ix]:.2f} pp",
                      f"{int(T['b'][ix])} / {int(T['c'][ix])}"]
            el = int(T["local_clusters"][ki, gi, 0, 0])
            r += [pct(T["viol_clusters"][ki, gi, 1, 0] / max(1, el), 2),
                  pct(T["viol_clusters"][ki, gi, 2, 0] / max(1, el), 2)]
            rows.append(r)
    out += ["**Strict variants (upstream residual, p = 1e-3, time-edge "
            "rule on).** A cluster whose matched path leaves radius r of "
            "its flags is not decoded locally. Violations are a share of "
            "the clusters that qualify without the locality test.\n",
            table(["d", "p", "k", "g", "gain, non-strict", "b / c",
                   "gain, strict r=g", "b / c", "gain, strict r=g/2",
                   "b / c", "violations r=g", "violations r=g/2"], rows),
            ""]
    rows = []
    for j in J:
        if j["error_rate"] != 1e-3:
            continue
        T = P.ld_table(j, "up")
        for (k, g) in ((8, 2), (8, 3), (8, 4), (8, 6)):
            ix = (KS.index(k), GS.index(g), 0, 1)
            b, c_ = int(T["b"][ix]), int(T["c"][ix])
            rows.append([*dp(j), k, g, pct(T["cov"][ix], 2),
                         f"+{100 * T['gain'][ix]:.2f} pp",
                         red(T["traffic_reduction"][ix]),
                         int(T["wrong_new"][ix]), f"{b} / {c_}",
                         f"{P.sign_test(b, c_):.1e}"])
    out += ["**Sensitivity: time-edge rule off (`te=off`; valid only for "
            "isolated windows; upstream residual, p = 1e-3).**\n",
            table(["d", "p", "k", "g", "coverage", "gain",
                   "traffic reduction", "new wrong (gross)", "b / c",
                   "sign-test p"], rows), ""]
    # ceiling check
    bad = tot = 0
    for j in J:
        j1 = P.load_point("D1", j["distance"], j["error_rate"])
        if j1 is None:
            continue
        for t in P.TRACKS:
            ce = j1["c"][f"{t}/L2/ceiling"]
            res = j["c"][f"{t}/ld/res_new"][:, :, 0, :].transpose(2, 1, 0)
            tot += 1
            bad += not np.array_equal(ce, res)
    S["d3_ceiling_check"] = [tot - bad, tot]
    out += [f"**D1 ceiling vs D3.** Non-strict LocalDecode resolves a "
            f"window exactly when the D1 ceiling condition holds, so the "
            f"two counts must be identical on the same shots: they are in "
            f"{tot - bad} of {tot} (point, track) pairs. The only gap to "
            f"the ceiling is the strict locality test (table above).", "",
            "![local decode](artifacts/phase5/plots/d3_local_decode.png)",
            ""]
    return "\n".join(out)


# ---------------------------------------------------------------- D4 ----

def d4(S):
    J = pts("D4")
    fn = path.join(ART, "best_config.json")
    if not J or not path.exists(fn):
        return "## D4. Hybrid\n\nNo results.\n"
    B = json.load(open(fn))
    S["best_config"] = B
    ki, gi, si, mi = B["ki"], B["gi"], B["si"], B["mi"]
    out = ["## D4. Hybrid (`experiments/phase5_run.py D4`)\n",
           f"**Selected setting (pre-registered rule):** k = {B['k']}, "
           f"g = {B['g']}, strict = {B['strict']}, m = {B['m']}. "
           f"{B['n_passing']} of 48 (k, g, strict) settings passed the "
           f"d = 7 / d = 9 test"
           + (" -- **selection failed, fallback used**"
              if B["selection_failed"] else "") + ". "
           f"Constraint points for the selected setting: "
           + "; ".join(f"d={x['d']} p={x['p']:g}: b/c = {x['b']}/{x['c']}"
                       for x in B["constraint_points"]) + ". "
           f"Worst-case path containment by m: "
           f"{B['worst_containment_by_m']}. "
           + " ".join(B["notes"]), "",
           "Hybrid decodes qualifying clusters locally and partially "
           "forwards the rest. Its logical outcome is identical to "
           "partial forwarding's (local and room-temperature decoding are "
           "the same computation on the same cluster); only the data sent "
           "differs.\n"]
    for t, lab in (("up", "Upstream residual"), ("syn", SYN)):
        rows = []
        for j in J:
            c, n, N = j["c"], j["num_shots"], j["window_bits"]
            q = f"{t}/hy/"
            nf = max(1, int(c[f"{t}/n_fwd"]))
            ub = nf * N
            ix = (ki, gi, si)
            ra = c[q + "bits_addr"][ix][mi] / ub
            r = c[q + "bits"][ix][mi] / ub
            fl = c[q + "flaglist_bits"][ix] / ub
            b, cc = (int(x) for x in c[q + "disc_base"])
            bm, cm = (int(x) for x in c[q + "disc_mwpm"])
            if j["distance"] == 15 and j["error_rate"] == 1e-3:
                S[f"d15_hy_ratio_addr_{t}"] = float(ra)
                S[f"d15_hy_reduction_{t}"] = float(1 / ra) if ra else None
            rows.append([*dp(j), pct(c[q + "win_resolved"][ix] / nf),
                         pct(r, 2), pct(ra, 2),
                         f"{1 / ra:.1f}x" if ra else "inf", pct(fl, 2),
                         sci(int(c[f"{t}/err_mwpm"]) / n),
                         sci(int(c[f"{t}/err_base"]) / n),
                         sci(int(c[q + "err"]) / n), f"{b} / {cc}",
                         f"{P.sign_test(b, cc):.1e}", f"{bm} / {cm}"])
        out += [f"**{lab}.**\n",
                table(["d", "p", "fwd windows fully resolved locally",
                       "data ratio", "data ratio +addr",
                       "reduction (+addr)", "flag-list ratio", "full MWPM",
                       "baseline + MWPM", "Hybrid", "Hybrid vs baseline "
                       "b / c", "sign-test p", "vs full MWPM b / c"],
                      rows), ""]
    return "\n".join(out)


# ---------------------------------------------------------------- D5 ----

def d5(S):
    j = P.load_point("D5", 11, 1e-3)
    if j is None:
        MISSING.append("D5 d=11 p=0.001")
        return "## D5. Safety at scale\n\nNo results.\n"
    n = j["num_shots"]
    B = j.get("best_config") or {}
    S["d5_shots"] = n
    S["d5_stopped_by_deadline"] = j["stopped_by_deadline"]
    out = ["## D5. Safety at scale (`experiments/phase5_run.py D5`)\n",
           f"d = 11, p = 1e-3, **{n:,} shots** "
           f"({j['runtime_seconds'] / 3600:.2f} h"
           + (", stopped by the 1.5 h cap" if j["stopped_by_deadline"]
              else ", shot target reached") + "). "
           "Upper bounds are one-sided 95% Clopper-Pearson, per window "
           "(all windows in the denominator).\n"]
    S["d5"] = {}
    for t, lab in (("up", "Upstream residual (baseline: upstream + MWPM)"),
                   ("syn", f"{SYN} (baseline: Pinball + R + MWPM)")):
        T = P.ld_table(j, t)
        c = j["c"]
        rows = [["baseline", "--", pct(T["base_cov"], 3), "--",
                 T["base_wrong"], "--", "--", "--", "--", "--"]]
        sets = []
        if B:
            sets.append((B["k"], B["g"], B["si"], "selected"))
        for (k, g) in ((8, 2), (4, 2), (2, 2), (8, 3), (4, 3), (8, 4),
                       (4, 4)):
            for si in (0, 1, 2):
                if not (B and (k, g, si) == (B["k"], B["g"], B["si"])):
                    sets.append((k, g, si, ""))
        for k, g, si, tag in sets:
            ix = (KS.index(k), GS.index(g), si, 0)
            w, b, c_ = (int(T[x][ix]) for x in ("wrong_new", "b", "c"))
            if si == 0 or tag:
                rows.append([f"LocalDecode(k={k}, g={g}, "
                             f"strict={STRICT[si]})", tag,
                             pct(T["cov"][ix], 3),
                             f"{T['traffic_reduction'][ix]:.3f}x", w,
                             sci(P.cp_upper(w, n)), f"{b} / {c_}",
                             sci(P.cp_upper(b, n)),
                             f"{P.sign_test(b, c_):.1e}",
                             pct(T["agree_mwpm"][ix], 4)
                             if T["res_new"][ix] else "n/a"])
        q = f"{t}/hy/"
        hb, hc = (int(x) for x in c[q + "disc_base"])
        rows.append(["Hybrid / PartialForward (any k, g, m)", "",
                     "--", "--", "--", "--", f"{hb} / {hc}",
                     sci(P.cp_upper(hb, n)), f"{P.sign_test(hb, hc):.1e}",
                     "--"])
        jb, jc = (int(x) for x in c[f"{t}/pf/joint_disc_base"])
        rows.append(["joint residual (reference)", "", "--", "--", "--",
                     "--", f"{jb} / {jc}", sci(P.cp_upper(jb, n)),
                     f"{P.sign_test(jb, jc):.1e}", "--"])
        out += [f"**{lab}.** End-to-end errors: full MWPM "
                f"{int(c[f'{t}/err_mwpm'])}, baseline + MWPM "
                f"{T['err_base']}, Hybrid {int(c[q + 'err'])}.\n",
                table(["variant", "", "coverage", "traffic reduction",
                       "new wrong (gross)", "95% UB gross", "b / c",
                       "95% UB on b", "sign-test p",
                       "agrees with full MWPM"], rows), ""]
        S["d5"][t] = {"err_mwpm": int(c[f"{t}/err_mwpm"]),
                      "err_base": T["err_base"],
                      "base_wrong": T["base_wrong"],
                      "err_hybrid": int(c[q + "err"]),
                      "hybrid_b": hb, "hybrid_c": hc,
                      "hybrid_b_ub": P.cp_upper(hb, n),
                      "joint_b": jb, "joint_c": jc}
    return "\n".join(out)


# ---------------------------------------------------------------- D6 ----

def d6(S):
    J = pts("D6", ds=(11, 15))
    rows = [[k, n_assignments(k), brute_ops(k), table_lookups(k)]
            for k in range(1, 9)]
    out = ["## D6. Cost model (`experiments/phase5_run.py D6`)\n",
           "**Analytic.** Brute force = try every way to pair the k flags "
           "with each other or with the boundary. Operations = additions "
           "plus comparisons of `src/local_decoder.brute_force` (tested "
           "against the closed form). Table entries = precomputed "
           "distances read. Not counted: finding the clusters and testing "
           "isolation.\n",
           table(["k flags", "assignments", "operations",
                  "distance-table entries"], rows), ""]
    if not J:
        return "\n".join(out + ["No measured results.\n"])
    rows = []
    S["d6"] = {}
    for j in J:
        c, n = j["c"], j["num_shots"]
        for t in ("up", "syn"):
            q = f"{t}/cost/"
            for gj, g in enumerate(P.COST_GS):
                for ki, k in enumerate(KS):
                    vals, cnts = (np.array(x) for x in
                                  c[q + "hist_ops"][f"k={k},g={g}"])
                    cdf = np.cumsum(cnts) / cnts.sum()
                    p99 = int(vals[np.searchsorted(cdf, 0.99)])
                    p999 = int(vals[np.searchsorted(cdf, 0.999)])
                    mean = float((vals * cnts).sum() / cnts.sum())
                    nd = c[q + "hist_ndec"][ki, gj]
                    wa = max(1, int(c[q + "win_any"][ki, gj]))
                    ds_ = c[q + "dec_size"][ki, gj]
                    tot = max(1, ds_.sum())
                    S["d6"][f"{t}_d{j['distance']}_p{j['error_rate']:g}"
                            f"_k{k}_g{g}"] = {"mean": mean, "p99": p99}
                    if t == "up" or (g == 2 and k in (4, 8)):
                        rows.append([
                            *dp(j), "upstream" if t == "up" else SYN, g, k,
                            f"{mean:.2f}", p99, p999, int(vals.max()),
                            f"{hist_mean(nd):.3f}",
                            f"{float((vals * cnts).sum()) / wa:.1f}",
                            hist_q(nd, 0.99),
                            pct(ds_[1] / tot), pct(ds_[2] / tot),
                            pct(ds_[3:5].sum() / tot),
                            pct(ds_[5:].sum() / tot)])
    out += ["**Measured** (non-strict, time-edge rule on). Operations per "
            "window = sum over the clusters LocalDecode(k, g) would decode "
            "in that window, whether or not the window ends up resolved; "
            "windows with no qualifying cluster count as 0.\n",
            table(["d", "p", "residual", "g", "k", "mean ops / window",
                   "99th pct", "99.9th pct", "max",
                   "mean clusters decoded / window",
                   "mean ops / window with any", "99th pct clusters",
                   "decoded clusters of size 1", "2", "3-4", "5-8"],
                  rows), ""]
    return "\n".join(out)


# ---------------------------------------------------------------- D7 ----

def d7(S):
    fn = path.join(ART, "seam_control", "d=7_e=0.0010_W=5.json")
    if not path.exists(fn):
        MISSING.append("D7")
        return "## D7. Seam control\n\nNo results.\n"
    j = json.load(open(fn))
    S["d7"] = {a: {"ler": r["per_window_ler"], "errors": r["errors"],
                   "ratio": r["ratio_to_continuous_mwpm"]}
               for a, r in j["arms"].items()}
    S["d7"]["mixed_errors"] = j["up_spliced_errors_in_mixed_runs"]
    S["d7"]["runs"] = j["num_runs"]
    names = {"mwpm_continuous": "continuous MWPM (one decode of the whole "
                                "history)",
             "up_spliced": "upstream Pinball, spliced frame (forwarded "
                           "windows decoded jointly)",
             "up_rawfallback": "upstream Pinball, raw-history fallback",
             "win_closed": "**MWPM window by window, no predecoder, "
                           "closed cuts (the missing control)**",
             "win_open": "MWPM window by window, open cuts (extra "
                         "control)"}
    ref3 = {"mwpm_continuous": "8.85e-05 (885)",
            "up_spliced": "3.19e-04 (3184)",
            "up_rawfallback": "9.19e-05 (919)"}
    rows = []
    for a, r in j["arms"].items():
        b, c_ = r["discordant_vs_continuous"]
        rows.append([names[a], f"{r['per_window_ler']:.2e} "
                     f"({r['errors']})",
                     f"{r['ratio_to_continuous_mwpm']:.2f}x",
                     f"{b} / {c_}", f"{r['sign_test_p_vs_continuous']:.1e}",
                     ref3.get(a, "not run")])
    out = ["## D7. Seam control (`experiments/seam_control.py`)\n",
           f"d = {j['distance']}, p = {j['error_rate']:g}, W = {j['W']}, "
           f"**{j['num_runs']:,} continuous runs**, all arms on the same "
           f"runs. Per-logical-window LER, error counts in parentheses. "
           f"Discordant = (arm wrong, continuous right) / (reverse).\n",
           table(["arm", "per-window LER", "vs continuous MWPM",
                  "discordant vs continuous", "sign-test p",
                  "phase 3 D4 (different samples)"], rows), "",
           f"Upstream spliced: {j['up_spliced_errors_in_mixed_runs']} of "
           f"{j['arms']['up_spliced']['errors']} errors are in runs that "
           f"mix resolved and forwarded windows "
           f"({j['runs_mixed_pct']:.1f}% of runs are mixed; "
           f"{j['runs_all_resolved_pct']:.1f}% resolve every window).", "",
           "![seam control](artifacts/phase5/plots/d7_seam_control.png)",
           ""]
    return "\n".join(out)


# ------------------------------------------------------- decision rule --

def decision(S):
    j15 = P.load_point("D3", 15, 1e-3)
    h15 = P.load_point("D4", 15, 1e-3)
    j5 = P.load_point("D5", 11, 1e-3)
    if j15 is None or j5 is None:
        S["verdict"] = None
        return ("## Decision rule\n\nNot evaluable: needs D3 at d = 15, "
                "p = 1e-3 and D5.\n")
    n5 = j5["num_shots"]
    T15, T5 = P.ld_table(j15, "up"), P.ld_table(j5, "up")
    B = S.get("best_config") or {}
    cand = []
    for ki, k in enumerate(KS):
        for gi, g in enumerate(GS):
            for si in range(3):
                ix = (ki, gi, si, 0)
                red = float(T15["traffic_reduction"][ix])
                b, w = int(T5["b"][ix]), int(T5["wrong_new"][ix])
                cand.append({"kind": "LocalDecode", "k": k, "g": g,
                             "strict": STRICT[si], "reduction": red,
                             "b": b, "gross": w,
                             "res_d11": int(T5["res_new"][ix]),
                             "ub_b": P.cp_upper(b, n5),
                             "ub_gross": P.cp_upper(w, n5),
                             "selected": bool(B) and (k, g, si) == (
                                 B["k"], B["g"], B["si"])})
    if h15 is not None:
        c, N = h15["c"], h15["window_bits"]
        ub = int(c["up/n_fwd"]) * N
        hb = int(j5["c"]["up/hy/disc_base"][0])
        for ki, k in enumerate(KS):
            for gi, g in enumerate(GS):
                for si in range(3):
                    for mi, m in enumerate(MS):
                        bits = int(c["up/hy/bits_addr"][ki, gi, si, mi])
                        cand.append({
                            "kind": "Hybrid", "k": k, "g": g,
                            "strict": STRICT[si], "m": m,
                            "reduction": ub / bits if bits else
                            float("inf"), "b": hb, "gross": None,
                            "res_d11": None,
                            "ub_b": P.cp_upper(hb, n5), "ub_gross": None,
                            "selected": bool(B) and (k, g, si, m) == (
                                B["k"], B["g"], B["si"], B["m"])})

    def verdict(key):
        safe = [x for x in cand if x[key] is not None and x[key] < 3e-7]
        best = max(safe, key=lambda x: x["reduction"], default=None)
        nonvac = [x for x in safe if x.get("res_d11")]
        S[f"nonvacuous_safe_{key}"] = len(nonvac)
        if best is None:
            return "weak", None
        if best["reduction"] >= 2:
            return "strong", best
        if best["reduction"] < 1.3:
            return "weak", best
        return "moderate", best

    v_b, best_b = verdict("ub_b")
    lds = [x for x in cand if x["kind"] == "LocalDecode"]
    safe_g = [x for x in lds if x["ub_gross"] < 3e-7]
    best_g = max(safe_g, key=lambda x: x["reduction"], default=None)
    v_g = ("weak" if best_g is None or best_g["reduction"] < 1.3 else
           "strong" if best_g["reduction"] >= 2 else "moderate")
    S["verdict"] = {"primary_paired_b": v_b, "best_primary": best_b,
                    "gross_reading": v_g, "best_gross": best_g,
                    "d5_shots": n5}
    rows = []
    show = sorted(lds, key=lambda x: -x["reduction"])
    seen = set()
    for x in show:
        if x["strict"] != "none" and not x["selected"]:
            continue
        rows.append([f"LocalDecode(k={x['k']}, g={x['g']}, "
                     f"strict={x['strict']})"
                     + (" **selected**" if x["selected"] else ""),
                     f"{x['reduction']:.2f}x", f"{x['res_d11']:,}",
                     x["gross"],
                     sci(x["ub_gross"]), x["b"], sci(x["ub_b"]),
                     "yes" if x["ub_b"] < 3e-7 else "no",
                     "yes" if x["ub_gross"] < 3e-7 else "no"])
    hy = [x for x in cand if x["kind"] == "Hybrid"]
    if hy:
        for x in sorted(hy, key=lambda x: -x["reduction"]):
            key = x["selected"]
            if x["selected"] or ("max" not in seen):
                seen.add("max")
                rows.append([f"Hybrid(k={x['k']}, g={x['g']}, "
                             f"strict={x['strict']}, m={x['m']})"
                             + (" **selected**" if x["selected"]
                                else " (largest reduction)"),
                             f"{x['reduction']:.1f}x", "--", "--", "--",
                             x["b"],
                             sci(x["ub_b"]),
                             "yes" if x["ub_b"] < 3e-7 else "no", "--"])

    def name(x):
        if x is None:
            return "no setting passes the safety bound"
        s = f"{x['kind']}(k={x['k']}, g={x['g']}, strict={x['strict']}"
        s += f", m={x['m']})" if "m" in x else ")"
        s = (f"{s}, {x['reduction']:.2f}x"
             + (" (the pre-selected setting)" if x["selected"]
                else " (not the pre-selected setting)"))
        if x.get("res_d11") == 0:
            s += (". It resolves no new window at d = 11 (every round is "
                  "a time-edge round at g = 6), so its safety pass is "
                  "vacuous")
        return s
    out = ["## Decision rule (computed)\n",
           "Data reduction at d = 15, p = 1e-3 (D3 / D4) against the D5 "
           f"safety bound at d = 11 ({n5:,} shots; a count of 0 gives "
           f"{sci(P.cp_upper(0, n5))}). Upstream residual, time-edge rule "
           "on.\n",
           table(["setting", "data reduction at d=15",
                  "windows newly resolved at d=11",
                  "new wrong at d=11 (gross)", "95% UB", "paired b",
                  "95% UB on b", "b bound < 3e-7", "gross bound < 3e-7"],
                 rows), "",
           f"- **Primary reading (paired b): {v_b.upper()} lever.** Best "
           f"safe setting: {name(best_b)}.",
           f"- Gross reading (LocalDecode only): {v_g.upper()} lever. "
           f"Best safe setting: {name(best_g)}.", ""]
    return "\n".join(out)


# --------------------------------------------------------------- plots --

def plots():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(PLOTS, exist_ok=True)
    INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
    CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
    SEQ = ["#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"]
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
        "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.axisbelow": True, "legend.frameon": False,
        "figure.facecolor": "white", "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.titlelocation": "left"})
    made = []

    def save(fig, name):
        fig.savefig(path.join(PLOTS, name), dpi=150, bbox_inches="tight")
        plt.close(fig)
        made.append(name)

    def rate_line(ax, xs, ks, ns, color, label):
        '''Rate k/n per point; a zero count is drawn as a hollow marker
        at the 95% upper bound 3/n.'''
        xs, ks, ns = np.array(xs, float), np.array(ks, float), \
            np.array(ns, float)
        y = np.where(ks > 0, ks, 3.0) / ns
        ax.plot(xs, y, "-", color=color, lw=2, label=label)
        nz = ks > 0
        ax.plot(xs[nz], y[nz], "o", color=color, ms=5)
        ax.plot(xs[~nz], y[~nz], "o", mfc="white", mec=color, mew=1.5,
                ms=6)

    ds = P.GRID_D
    # D1: flags by cluster size, p = 1e-3
    J = [P.load_point("D1", d, 1e-3) for d in ds]
    if any(j is not None for j in J):
        fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.2), sharey=True)
        for ax, t, lab in zip(axes, ("up", "syn"),
                              ("upstream residual",
                               "after Pinball + R [syn f=0.6]")):
            bottom = np.zeros(len(ds))
            for bi, name in enumerate(P.SIZE_BINS):
                v = np.array([0 if j is None else
                              j["c"][f"{t}/L2/flags_sizebin"][bi]
                              / max(1, j["c"][f"{t}/L2/n_flags"])
                              for j in J]) * 100
                ax.bar(range(len(ds)), v, 0.6, bottom=bottom,
                       color=SEQ[bi], edgecolor="white", linewidth=1.5,
                       label=name)
                bottom += v
            ax.set_xticks(range(len(ds)), [f"d = {d}" for d in ds])
            ax.set_title(lab)
            ax.grid(axis="x", visible=False)
        axes[0].set_ylabel("share of residual flags (%)")
        axes[1].legend(title="flags per cluster", loc="center left",
                       bbox_to_anchor=(1.0, 0.5))
        fig.suptitle("Residual flags by cluster size (p = 1e-3, "
                     "g_link = 2)", x=0.02, y=1.06, ha="left",
                     fontweight="bold")
        save(fig, "d1_flags_by_size.png")
    # D2: data ratio and LER
    J = [P.load_point("D2", d, 1e-3) for d in ds]
    if any(j is not None for j in J):
        fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.3))
        ax = axes[0]
        for mi, m in enumerate(MS):
            v = [np.nan if j is None else 100 * j["c"]["up/pf/bits_addr"]
                 [0, mi] / (max(1, int(j["c"]["up/n_fwd"]))
                            * j["window_bits"]) for j in J]
            ax.plot(ds, v, "-o", color=CAT[mi], lw=2, ms=5,
                    label=f"margin m = {m}")
            ax.annotate(f"m = {m}", (ds[-1], v[-1]), xytext=(5, 0),
                        textcoords="offset points", va="center",
                        color=INK2)
        ax.set_yscale("log")
        ax.set_xticks(ds)
        ax.set_xlim(6.5, 17)
        ax.set_xlabel("code distance d")
        ax.set_ylabel("data sent, % of upstream (log)")
        ax.set_title("Partial forwarding: data sent (+address)")
        ax = axes[1]
        series = [("full MWPM", "up/err_mwpm", None),
                  ("upstream + MWPM", "up/err_base", None),
                  ("partial forwarding", "up/pf/err", 0),
                  ("joint residual", "up/pf/err_joint", None)]
        Jv = [j for j in J if j is not None]
        for si, (lab, key, idx) in enumerate(series):
            ks = [int(j["c"][key][idx]) if idx is not None
                  else int(j["c"][key]) for j in Jv]
            rate_line(ax, [j["distance"] for j in Jv], ks,
                      [j["num_shots"] for j in Jv], CAT[si], lab)
        ax.set_yscale("log")
        ax.set_xticks(ds)
        ax.set_xlabel("code distance d")
        ax.set_ylabel("logical error rate per window (log)")
        ax.set_title("End-to-end logical error rate (p = 1e-3)")
        ax.legend(fontsize=8, loc="center right")
        fig.text(0.99, 0.0, "hollow marker = zero errors seen, drawn at "
                 "the 95% upper bound 3/n", ha="right", fontsize=7,
                 color=INK2)
        fig.tight_layout()
        save(fig, "d2_partial_forward.png")
    # D3: coverage and b
    J = [P.load_point("D3", d, 1e-3) for d in ds]
    if any(j is not None for j in J):
        fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.3))
        sets = [(8, 2, 0, "LocalDecode(k=8, g=2)"),
                (8, 2, 1, "LocalDecode(k=8, g=2), strict r=g"),
                (8, 3, 2, "LocalDecode(k=8, g=3), strict r=g/2"),
                (8, 4, 2, "LocalDecode(k=8, g=4), strict r=g/2")]
        Jv = [j for j in J if j is not None]
        xs = [j["distance"] for j in Jv]
        ax = axes[0]
        ax.plot(xs, [100 * P.ld_table(j)["base_cov"] for j in Jv], "-o",
                color=INK2, lw=2, ms=5, label="upstream")
        for si, (k, g, st, lab) in enumerate(sets):
            ix = (KS.index(k), GS.index(g), st, 0)
            ax.plot(xs, [100 * P.ld_table(j)["cov"][ix] for j in Jv],
                    "-o", color=CAT[si], lw=2, ms=5, label=lab)
        ax.set_xticks(ds)
        ax.set_xlabel("code distance d")
        ax.set_ylabel("coverage (% of windows resolved)")
        ax.set_title("Coverage (p = 1e-3, time-edge rule on)")
        ax.legend(fontsize=7)
        ax = axes[1]
        for si, (k, g, st, lab) in enumerate(sets):
            ix = (KS.index(k), GS.index(g), st, 0)
            rate_line(ax, xs, [int(P.ld_table(j)["b"][ix]) for j in Jv],
                      [j["num_shots"] for j in Jv], CAT[si], lab)
        rate_line(ax, xs, [int(j["c"]["up/err_base"]) for j in Jv],
                  [j["num_shots"] for j in Jv], INK2,
                  "upstream + MWPM total error rate")
        ax.set_yscale("log")
        ax.set_xticks(ds)
        ax.set_xlabel("code distance d")
        ax.set_ylabel("rate per window (log)")
        ax.set_title("New errors (b): variant wrong, upstream+MWPM right")
        ax.legend(fontsize=7)
        fig.text(0.99, 0.0, "hollow marker = zero seen, drawn at the 95% "
                 "upper bound 3/n", ha="right", fontsize=7, color=INK2)
        fig.tight_layout()
        save(fig, "d3_local_decode.png")
    # D7
    fn = path.join(ART, "seam_control", "d=7_e=0.0010_W=5.json")
    if path.exists(fn):
        j = json.load(open(fn))
        labs = {"mwpm_continuous": "continuous MWPM",
                "up_rawfallback": "Pinball, raw-history fallback",
                "up_spliced": "Pinball, spliced frame",
                "win_closed": "MWPM per window, closed cuts",
                "win_open": "MWPM per window, open cuts"}
        order = list(labs)
        v = [j["arms"][a]["per_window_ler"] for a in order]
        fig, ax = plt.subplots(figsize=(6.6, 2.6))
        ax.barh(range(len(order)), v, 0.55, color=CAT[0])
        ax.set_yticks(range(len(order)), [labs[a] for a in order])
        ax.invert_yaxis()
        ax.set_xscale("log")
        for i, x in enumerate(v):
            ax.annotate(f"{x:.1e}  ({x / v[0]:.1f}x)", (x, i),
                        xytext=(4, 0), textcoords="offset points",
                        va="center", fontsize=8)
        ax.set_xlim(min(v) / 2, max(v) * 12)
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("logical error rate per window (log)")
        ax.set_title(f"Seam control: d = 7, p = 1e-3, W = 5, "
                     f"{j['num_runs']:,} runs")
        save(fig, "d7_seam_control.png")
    return made


def main():
    os.makedirs(ART, exist_ok=True)
    S = {}
    parts = [d1(S), d2(S), d3(S), d4(S), d5(S), d6(S), d7(S)]
    dec = decision(S)
    try:
        made = plots()
    except Exception:
        import traceback
        made = []
        print("plots failed:\n" + traceback.format_exc())
    miss = sorted(set(MISSING))
    status = ("All points present." if not miss else
              "**Missing points (failed, dropped or not yet run):** "
              + ", ".join(miss) + ".")
    red_fn = path.join(REPO, "docs", "phase5_reductions.md")
    if path.exists(red_fn):
        status += "\n\n" + open(red_fn).read().strip()
    body = "\n".join([dec] + parts)
    with open(path.join(ART, "SUMMARY.md"), "w") as f:
        f.write("# Phase 5 tables (auto-generated)\n\n" + status + "\n\n"
                + body)
    S["missing"] = miss
    P.C.atomic_write_json(path.join(ART, "summary.json"), S)
    assess_fn = path.join(REPO, "docs", "phase5_assessment.md")
    assess = (open(assess_fn).read().strip() if path.exists(assess_fn) else
              "*Assessment not written yet.*")
    section = "\n".join([
        BEGIN, "",
        "# Phase 5: cluster census, partial forwarding, local exact "
        "decoding (branch `cluster-census`)", "",
        assess, "", "---", "",
        "*Everything below this line is generated by "
        "`summarize_phase5.py` from `artifacts/phase5/`.* " + status, "",
        body, END])
    rfn = path.join(REPO, "RESULTS.md")
    txt = open(rfn).read()
    if BEGIN in txt and END in txt:
        txt = txt[:txt.index(BEGIN)] + section + txt[txt.index(END)
                                                     + len(END):]
    else:
        txt = txt.rstrip("\n") + "\n\n" + section + "\n"
    with open(rfn, "w") as f:
        f.write(txt)
    print(f"summary written; plots: {made}; missing: {miss}")
    print(json.dumps({k: v for k, v in S.items()
                      if k not in ("d6", "best_config")}, indent=1,
                     default=str))


if __name__ == "__main__":
    main()
