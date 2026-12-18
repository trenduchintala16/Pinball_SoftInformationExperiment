'''Quick self-checks of the compiled core (not a gate; the gates are gates.py and a3_compare.py).'''
import sys, time
import numpy as np
sys.path.insert(0, ".")
from promatch_study import pm_graph, pm_core

regime, d, p, n = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
t0 = time.time()
S = pm_graph.get_setup(regime, d, p)
G = S.G
print(f"setup {regime} d={d} p={p}: N={G.N} edges={len(G.eu)} boundary={np.isfinite(G.bw).sum()} "
      f"wbar={G.wbar:.3f} t={time.time()-t0:.1f}s")
core = pm_core.Core(G)
smp = S.sampler(123)
t0 = time.time(); flags, obs, _ = S.sample(smp, n); ts = time.time() - t0
t0 = time.time(); mw, mww = G.matching.decode_batch(flags, return_weights=True); tm = time.time() - t0
mw = mw[:, 0]
full = S.full_matching.decode_batch(smp.sample(1)[0][:0]) if False else None
fptr, fidx = pm_core.flags_to_csr(flags)
nf = np.diff(fptr)
print(f"sample {n/ts:.0f}/s  mwpm {n/tm:.0f}/s  mean flags {nf.mean():.2f}  share>10 {np.mean(nf>10):.4f} "
      f"mwpm errors {int((mw!=obs).sum())}")
# A5-style check
r = core.run(fptr, fidx, cap=10**6)
pred, wt = core.finish(r)
print("cap=inf equals MWPM:", bool(np.array_equal(pred, mw)), " weights equal:", bool(np.allclose(wt, mww)))
for cap in (6, 10, 16):
    t0 = time.time(); r = core.run(fptr, fidx, cap=cap); tc = time.time() - t0
    eng = nf > cap
    t0 = time.time(); pred, wt = core.finish(r, eng); tf = time.time() - t0
    pred[~eng] = mw[~eng]; wt[~eng] = mww[~eng]
    e = int((pred != obs).sum())
    print(f"cap {cap}: core {n/tc:.0f}/s finish {max(1,eng.sum())/max(tf,1e-9):.0f}/s engaged {eng.mean():.4f} "
          f"max flags after {r['flags_after'].max()} errors {e} "
          f"weight>=mwpm {bool(np.all(wt >= mww - 1e-6))} weight==mwpm {np.mean(np.abs(wt-mww)<1e-6):.5f} "
          f"cycles mean {r['cycles'][eng].mean() if eng.any() else 0:.1f} max {r['cycles'].max()} "
          f"steps {r['steps'].sum(0).tolist()} stuck {int((r['stats'][:,7]>0).sum())}")
for var in ("no_stranded_rule", "no_rescan", "no_early_stop"):
    r = core.run(fptr, fidx, cap=10, variant=var)
    eng = nf > 10
    pred, wt = core.finish(r, eng); pred[~eng] = mw[~eng]
    print(f"{var}: errors {int((pred != obs).sum())} flags after max {r['flags_after'].max()} "
          f"mean after {r['flags_after'][eng].mean() if eng.any() else 0:.2f} steps {r['steps'].sum(0).tolist()}")
r = core.run_upstream(fptr, fidx)
eng = nf > 10
pred, wt = core.finish(r, eng); pred[~eng] = mw[~eng]
print(f"upstream mode: errors {int((pred != obs).sum())} max after {r['flags_after'].max()} "
      f"reached {r['reached'][eng].sum(0).tolist()} cyc_up mean {r['cyc_up'][eng].mean() if eng.any() else 0:.1f}")
