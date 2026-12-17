"""Phase 8 D2 (hypothesis tests) and D3 (unsupervised look, information measure) on the error-correction runs.
Usage: partD.py key group [key group ...]   -> artifacts/phase8/D/D_<key>_<group>.json"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
from scipy.stats import kurtosis
rng = np.random.default_rng(808)
U_BINS = [-99, -3, -2.5, -2, -1.5, -1, -0.75, -0.5, -0.25, -0.1, 0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 99]
C_EDGES = np.array([0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 99]); V_EDGES = np.array([-99, -3, -2, -1, 1, 2, 3, 99])

def tmean(x, m): return float(x[m].mean()), float(x[m].std() / np.sqrt(max(m.sum(), 1))), int(m.sum())

def cmi(S, Fl, H, nperm=20):
    """Plug-in conditional mutual information I(S;F|H) in bits, with a within-H shuffle baseline."""
    def mi(s, f):
        n = len(s); ns = s.max() + 1; nf = f.max() + 1
        c = np.bincount(s * nf + f, minlength=ns * nf).reshape(ns, nf).astype(float); p = c / n
        ps = p.sum(1, keepdims=True); pf = p.sum(0, keepdims=True); m = p > 0
        return float((p[m] * np.log2(p[m] / (ps @ pf)[m])).sum())
    tot, base, hf = 0.0, np.zeros(nperm), 0.0
    for h in np.unique(H):
        m = H == h; w = m.mean(); s, f = S[m], Fl[m]
        tot += w * mi(s, f)
        pf = np.bincount(f) / len(f); pf = pf[pf > 0]; hf += w * float(-(pf * np.log2(pf)).sum())
        for i in range(nperm): base[i] += w * mi(rng.permutation(s), f)
    return {"I_bits": tot, "shuffled_mean": float(base.mean()), "shuffled_sd": float(base.std()), "I_minus_shuffled": tot - float(base.mean()),
            "z": float((tot - base.mean()) / max(base.std(), 1e-12)), "H(F|H)_bits": hf, "n": int(len(S))}

def run(key, name):
    F = Feat(key, name); G = F.G; R = F.R; anc = G.ancillas; lag = 1 if G.attrs.get("use_resets") else 2
    out = {"rounds": R, "shots": G.shots, "detector_lag": lag}
    nb = 10; blocks = np.array_split(np.arange(G.shots), nb)
    # ---------- H1a / H2: shape of the cluster cores ----------
    shape = {}
    for q in anc + G.data_qubits:
        fq = F.fits[q]; mu0, s0, mu1, s1 = fq["theta"]; x = G.soft[q].real.ravel().astype(float); y = G.soft[q].imag.ravel().astype(float); e = {}
        for s, mu, sd in ((0, mu0, s0), (1, mu1, s1)):
            yc = fq["across_centre"][s]; sy = fq["across_width"][s]
            m = (np.abs(x - mu) < 1.0 * sd) & (np.abs(y - yc) < 3 * sy)
            # along width from the mixture fit; across width robust; correlation within a symmetric window
            mm = (np.abs(x - mu) < 1.0 * sd) & (np.abs(y - yc) < 1.0 * sy); cs = []
            idx = np.where(mm)[0]
            for b in np.array_split(idx, nb): cs.append(np.corrcoef(x[b], y[b])[0, 1])
            e[f"state{s}"] = {"along_width": sd, "across_width": sy, "across_over_along": sy / sd, "core_corr_along_across": [float(np.mean(cs)), float(np.std(cs) / np.sqrt(nb))],
                              "across_excess_kurtosis_core_strip": float(kurtosis(y[np.abs(x - mu) < 1.0 * sd]))}
        e["width1_over_width0_along"] = s1 / s0; e["between_weight"] = fq["w"][2]; e["between_weight_relative_to_state1"] = fq["w"][2] / (fq["w"][1] + fq["w"][2])
        e["state_weights"] = fq["w"]; e["separation_widths"] = fq["separation_widths"]; e["threshold_minus_midpoint_widths"] = fq["threshold_minus_midpoint_widths"]
        # between-cluster points: across distribution vs clusters (H1b)
        u = F.u[q].ravel(); v = F.v[q].ravel(); mid = np.abs(x - (mu0 + mu1) / 2) < 0.3 * fq["width"]; c1 = np.abs(x - mu1) < s1; c0 = np.abs(x - mu0) < s0
        e["across_of_between_points"] = {"n": int(mid.sum()), "median_between": float(np.median(v[mid])), "median_c0": float(np.median(v[c0])), "median_c1": float(np.median(v[c1])),
                                         "rsd_between": float(1.4826 * np.median(np.abs(v[mid] - np.median(v[mid])))), "rsd_c1": float(1.4826 * np.median(np.abs(v[c1] - np.median(v[c1]))))}
        shape[q] = e
    out["H1a_H2_shape"] = shape
    # ---------- H1c / H6a: flags vs signed along-position of readout t ----------
    pos = {}
    for q in anc:
        D = F.D[q]; e = []
        ts = [t for t in range(max(lag, 2), R - 3) if all(F.didx[q][t + k] >= 0 for k in range(0, 4)) and F.didx[q][t - 1] >= 0]
        u = np.concatenate([F.u[q][:, t] for t in ts]); lk = np.concatenate([F.leak[q][:, t] > 0.5 for t in ts])
        Dk = {k: np.concatenate([D[:, t + k] for t in ts]) for k in range(-1, 4)}
        b = np.digitize(u, U_BINS) - 1
        for i in range(len(U_BINS) - 1):
            m = (b == i) & ~lk
            if m.sum() < 50: continue
            row = {"u_bin": [U_BINS[i], U_BINS[i + 1]], "n": int(m.sum())}
            for k in range(-1, 4): row[f"P(D[t{k:+d}])"] = float(Dk[k][m].mean())
            row["P(D[t]&D[t+%d])" % lag] = float((Dk[0][m] & Dk[lag][m]).mean()); row["P(D[t+1]&D[t+2])"] = float((Dk[1][m] & Dk[2][m]).mean()); row["P(D[t]&D[t+1])"] = float((Dk[0][m] & Dk[1][m]).mean())
            e.append(row)
        pos[q] = e
    out["H1c_H6a_flags_vs_along_position"] = pos
    # ---------- H1d / H6b / H3c: off-axis (leakage-like) cluster ----------
    leak = {}
    for q in anc:
        fq = F.fits[q]; g = fq.get("gmm3"); e = {"has_cluster": is_leak_cluster(fq)}
        if g: e.update({"gmm3_weight": g["weights"][g["third"]], "along_from_c1_widths": g["third_along_from_c1_widths"], "across_widths": g["third_across_from_axis_widths"], "bic2_minus_bic3": g["bic2"] - g["bic3"], "third_sd": g["third_sd"]})
        if e["has_cluster"] and R >= 8:
            lk = F.leak[q] > 0.5; D = F.D[q]
            e["population_by_round"] = lk.mean(0).tolist(); e["hard_bit_of_leak_like"] = float(G.hard[q][lk].mean())
            e["persistence"] = {f"lag{l}": {"P(leak[t+l]|leak[t])": float((lk[:, :-l] & lk[:, l:]).sum() / lk[:, :-l].sum()), "P(leak[t+l]|not leak[t])": float((~lk[:, :-l] & lk[:, l:]).sum() / (~lk[:, :-l]).sum())} for l in (1, 2, 3, 4)}
            # flag rate around a leak-like readout vs matched control (confident hard-1 readout, same rounds)
            ts = [t for t in range(2, R - 5)]
            a = np.concatenate([lk[:, t] & ~lk[:, t - 1] for t in ts]); ctl = np.concatenate([(~lk[:, t]) & (F.u[q][:, t] > 1.5) & ~lk[:, t - 1] for t in ts])
            fr = {}
            for k in range(-1, 6):
                d = np.concatenate([D[:, t + k] for t in ts]); fr[f"same_ancilla_lag{k:+d}"] = {"after_leak_onset": float(d[a].mean()), "control": float(d[ctl].mean())}
            for q2 in anc:
                if q2 == q: continue
                for k in (0, 1, 2, 3):
                    d = np.concatenate([F.D[q2][:, t + k] for t in ts]); fr[f"ancilla{q2}_lag{k:+d}"] = {"after_leak_onset": float(d[a].mean()), "control": float(d[ctl].mean())}
            e["flags_around_leak_onset"] = fr; e["n_onsets"] = int(a.sum())
            # which previous hard bit precedes an onset
            e["P(prev_hard=1|onset)"] = float(np.concatenate([G.hard[q][:, t - 1] for t in ts])[a].mean()); e["P(prev_hard=1|control)"] = float(np.concatenate([G.hard[q][:, t - 1] for t in ts])[ctl].mean())
        leak[q] = e
    out["H1d_leak"] = leak
    # ---------- H3a: memory between consecutive readouts ----------
    mem = {}
    for q in anc:
        fq = F.fits[q]; mu0, s0, mu1, s1 = fq["theta"]; sb = fq["width"]; e = {}
        xt = G.soft[q].real[:, 1:].ravel().astype(float); vt = F.v[q][:, 1:].ravel(); ht = G.hard[q][:, 1:].ravel(); hp = G.hard[q][:, :-1].ravel()
        ok = (F.leak[q][:, 1:].ravel() < 0.1) & (F.leak[q][:, :-1].ravel() < 0.1); up = F.conf[q][:, :-1].ravel() > 1.0
        for s, mu, sd in ((0, mu0, s0), (1, mu1, s1)):
            core = (np.abs(xt - mu) < 1.0 * sd) & ok & up
            a = tmean(xt, core & (hp == 1)); b = tmean(xt, core & (hp == 0)); av = tmean(vt, core & (hp == 1)); bv = tmean(vt, core & (hp == 0))
            # permutation null: shuffle previous bits among core points
            hps = hp[core]; xs = xt[core]; vs = vt[core]; nx, nv = [], []
            for _ in range(20):
                p = rng.permutation(hps); nx.append(xs[p == 1].mean() - xs[p == 0].mean()); nv.append(vs[p == 1].mean() - vs[p == 0].mean())
            e[f"current={s}"] = {"along_shift_widths_prev1_minus_prev0": (a[0] - b[0]) / sb, "along_null_sd": float(np.std(nx) / sb),
                                 "across_shift_widths_prev1_minus_prev0": av[0] - bv[0], "across_null_sd": float(np.std(nv)), "n": [a[2], b[2]]}
        # noise correlation between consecutive readouts: across residuals
        v0 = F.v[q][:, :-1].ravel()[ok]; v1 = F.v[q][:, 1:].ravel()[ok]; cc = np.corrcoef(v0, v1)[0, 1]
        e["across_residual_corr_consecutive"] = [float(cc), float(1 / np.sqrt(len(v0)))]
        mem[q] = e
    out["H3a_memory"] = mem
    # ---------- H4: crosstalk between simultaneously read qubits ----------
    xt = {}
    for qa in anc:
        fa = F.fits[qa]; mu0, s0, mu1, s1 = fa["theta"]; xa = G.soft[qa].real.ravel().astype(float); va = F.v[qa].ravel(); oka = F.leak[qa].ravel() < 0.1
        ra = np.where(G.hard[qa].ravel() == 1, xa - mu1, xa - mu0) / fa["width"]
        for qb in anc:
            if qa == qb: continue
            hb = G.hard[qb].ravel(); okb = (F.leak[qb].ravel() < 0.1) & (F.conf[qb].ravel() > 1.0); e = {}
            for s, mu, sd in ((0, mu0, s0), (1, mu1, s1)):
                core = (np.abs(xa - mu) < 1.0 * sd) & oka & okb
                d_al = (xa[core & (hb == 1)].mean() - xa[core & (hb == 0)].mean()) / fa["width"]; d_ac = va[core & (hb == 1)].mean() - va[core & (hb == 0)].mean()
                xs, vs, hs = xa[core], va[core], hb[core]; nx, nv = [], []
                for _ in range(10):
                    p = rng.permutation(hs); nx.append((xs[p == 1].mean() - xs[p == 0].mean()) / fa["width"]); nv.append(vs[p == 1].mean() - vs[p == 0].mean())
                e[f"A={s}"] = {"along_shift_widths": float(d_al), "along_null_sd": float(np.std(nx)), "across_shift_widths": float(d_ac), "across_null_sd": float(np.std(nv))}
            m = oka & (F.leak[qb].ravel() < 0.1); vb = F.v[qb].ravel(); fb = F.fits[qb]; xb = G.soft[qb].real.ravel().astype(float)
            rb = np.where(hb == 1, xb - fb["theta"][2], xb - fb["theta"][0]) / fb["width"]
            e["corr_across_across"] = float(np.corrcoef(va[m], vb[m])[0, 1]); e["corr_along_resid"] = float(np.corrcoef(ra[m], rb[m])[0, 1]); e["corr_null_sd"] = float(1 / np.sqrt(m.sum()))
            e["corr_across_A_along_resid_B"] = float(np.corrcoef(va[m], rb[m])[0, 1])
            xt[f"{qa}<-{qb}"] = e
    # data qubits (final readout only) against each other and ancillas' final readout
    fin = {q: (F.v[q][:, -1], F.u[q][:, -1], G.hard[q][:, -1]) for q in anc + G.data_qubits}
    dq = {}
    for qa in G.data_qubits:
        for qb in anc + G.data_qubits:
            if qa == qb: continue
            va, ua, ha = fin[qa]; vb, ub, hb = fin[qb]
            dq[f"{qa}<-{qb}"] = {"corr_across_across": float(np.corrcoef(va, vb)[0, 1]), "across_shift_by_B_bit": float(va[hb == 1].mean() - va[hb == 0].mean()), "null_sd": float(2 / np.sqrt(len(va)))}
    out["H4_crosstalk_ancillas"] = xt; out["H4_crosstalk_final_round_data_qubits"] = dq
    # ---------- H8: across coordinate vs flags at fixed (confident) along position ----------
    h8 = {}
    for q in anc:
        ts = [t for t in range(lag, R - lag) if F.didx[q][t] >= 0 and F.didx[q][t + lag] >= 0]
        v = np.concatenate([F.v[q][:, t] for t in ts]); c = np.concatenate([F.conf[q][:, t] for t in ts]); h = np.concatenate([G.hard[q][:, t] for t in ts])
        d = np.concatenate([(F.D[q][:, t] == 1) | (F.D[q][:, t + lag] == 1) for t in ts]); rows = []
        for hb in (0, 1):
            for lo, hi in zip(V_EDGES[:-1], V_EDGES[1:]):
                m = (c > 2) & (h == hb) & (v >= lo) & (v < hi)
                if m.sum() > 100: rows.append({"hard": hb, "across_bin_widths": [float(lo), float(hi)], "n": int(m.sum()), "P(any own flag)": float(d[m].mean()), "se": float(np.sqrt(d[m].mean() * (1 - d[m].mean()) / m.sum()))})
        h8[q] = rows
    out["H8_across_vs_flags_confident_readouts"] = h8
    # ---------- D3: information beyond the hard bit ----------
    info = {}; pool = {}
    for q in anc:
        need = 3
        ts = [t for t in range(max(lag, 1), R - need) if F.didx[q][t] >= 0]
        cb = np.digitize(np.concatenate([F.conf[q][:, t] for t in ts]), C_EDGES) - 1; vb = np.digitize(np.concatenate([F.v[q][:, t] for t in ts]), V_EDGES) - 1
        H = np.concatenate([G.hard[q][:, t] for t in ts]).astype(int); D = lambda k: np.concatenate([F.D[q][:, t + k] for t in ts]).astype(int)
        own = D(0) * 2 + D(lag)
        nxt_idx = [k for k in (1, 2, 3) if k != lag]; nxt = sum(D(k) * (2 ** i) for i, k in enumerate(nxt_idx))
        nb_q = [q2 for q2 in anc if q2 != q]; nbr = sum(np.concatenate([F.D[q2][:, t] for t in ts]).astype(int) * (2 ** i) for i, q2 in enumerate(nb_q))
        S1 = cb; S2 = cb * (len(V_EDGES) - 1) + vb
        e = {"own_flags_(D[t],D[t+%d])" % lag: {"along_only": cmi(S1, own, H), "along_and_across": cmi(S2, own, H), "across_only": cmi(vb, own, H)},
             "later_flags_not_containing_readout_%s" % str(["D[t+%d]" % k for k in nxt_idx]): {"along_only": cmi(S1, nxt, H), "along_and_across": cmi(S2, nxt, H), "across_only": cmi(vb, nxt, H)},
             "later_flags_given_hard_and_own_flags": {"along_and_across": cmi(S2, nxt, H * 4 + own)},
             "next_round_flag_only_D[t+1]": {"along_and_across": cmi(S2, D(1), H)} if lag != 1 else None,
             "same_round_flags_of_other_ancillas": {"along_and_across": cmi(S2, nbr, H)}}
        info[q] = e
        for k, v in e.items():
            if v is None: continue
            for kk, vv in v.items(): pool.setdefault(k, {}).setdefault(kk, []).append((vv["I_minus_shuffled"], vv["I_bits"], vv["shuffled_mean"], vv["shuffled_sd"], vv["H(F|H)_bits"]))
    info["pooled_mean_over_ancillas"] = {k: {kk: {"I_minus_shuffled": float(np.mean([a[0] for a in vv])), "I_bits": float(np.mean([a[1] for a in vv])), "shuffled_mean": float(np.mean([a[2] for a in vv])),
                                                 "shuffled_sd": float(np.mean([a[3] for a in vv])), "H(F|H)_bits": float(np.mean([a[4] for a in vv]))} for kk, vv in v.items()} for k, v in pool.items()}
    out["D3_information"] = info
    return out

def gmm_look(key, name):
    """D3: mixtures with 2, 3, 4 components per qubit; outliers."""
    from sklearn.mixture import GaussianMixture
    F = Feat(key, name); G = F.G; out = {}
    for q in G.ancillas + G.data_qubits:
        fq = F.fits[q]; mu0, s0, mu1, s1 = fq["theta"]; sb = fq["width"]; yc = np.mean(fq["across_centre"]); sy = np.mean(fq["across_width"])
        z = G.soft[q].ravel(); i = rng.choice(len(z), min(200_000, len(z)), replace=False); X = xy(z[i]); e = {"n": len(i)}
        for k in (2, 3, 4):
            g = GaussianMixture(k, n_init=4, random_state=k, max_iter=400).fit(X)
            comps_ = sorted([{"weight": float(w), "along_from_threshold_widths": float((m[0] - fq["threshold"]) / sb), "across_widths": float((m[1] - yc) / sy),
                              "sd_along_widths": float(np.sqrt(c[0, 0]) / sb), "sd_across_widths": float(np.sqrt(c[1, 1]) / sy)} for w, m, c in zip(g.weights_, g.means_, g.covariances_)], key=lambda d: -d["weight"])
            e[f"k={k}"] = {"bic": float(g.bic(X)), "components": comps_}
            if k == 4: g4 = g
            if k == 3: g3 = g
        # outliers: Mahalanobis distance > 4.5 from every component of the 3-component fit
        Xa = xy(z); d2 = np.min([np.einsum("ni,ij,nj->n", Xa - m, np.linalg.inv(c), Xa - m) for m, c in zip(g3.means_, g3.covariances_)], 0)
        o = d2 > 4.5 ** 2; shots = (np.where(o)[0] // G.soft[q].shape[1])
        e["outliers"] = {"count": int(o.sum()), "expected_gaussian": float(len(z) * np.exp(-4.5 ** 2 / 2)), "share": float(o.mean()),
                         "mean_along_from_threshold_widths": float(((Xa[o, 0] - fq["threshold"]) / sb).mean()) if o.sum() else None, "mean_across_widths": float(((Xa[o, 1] - yc) / sy).mean()) if o.sum() else None,
                         "share_hard1": float(G.hard[q].ravel()[o].mean()) if o.sum() else None, "share_across_negative": float((Xa[o, 1] < yc).mean()) if o.sum() else None,
                         "shots_with_2plus_outliers": int((np.bincount(shots, minlength=G.shots) >= 2).sum()), "outlier_shot_index_quartiles": np.quantile(shots, [0.25, 0.5, 0.75]).tolist() if o.sum() else None}
        out[q] = e
    return out

if __name__ == "__main__":
    a = sys.argv[1:]
    for key, name in zip(a[::2], a[1::2]):
        try:
            res = run(key, name); save_json("D", f"D_{key}_{name}", res)
            pm = res["D3_information"]["pooled_mean_over_ancillas"]; print(key, name, {k: round(v.get("along_and_across", {}).get("I_minus_shuffled", 0), 5) for k, v in pm.items()}, flush=True)
            save_json("D", f"D3_gmm_{key}_{name}", gmm_look(key, name))
        except Exception:
            import traceback; traceback.print_exc()
