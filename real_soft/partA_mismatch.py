"""Phase 8 A: characterise the shots whose stored hard bits are not the thresholded soft values."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
out = {}
for key in FILES:
    for name, R in groups(key):
        G = Group(key, name); f = get_fits(key, name)
        for q in f:
            if not f[q].get("n_shots_with_disagreement"): continue
            x = G.soft[q].real; h = G.hard[q]; c = f[q]["threshold"]; bad = ((x > c) != h).any(1); rows = np.where(bad)[0]
            runs = np.split(rows, np.where(np.diff(rows) > 3)[0] + 1); inb = np.zeros(G.shots, bool)
            for r in runs: inb[r.min():r.max() + 1] = True
            out[f"{key}/{name}/q{q}"] = {"n_shots_with_disagreement": int(bad.sum()), "n_blocks": len(runs), "block_lengths": [int(r.max() - r.min() + 1) for r in runs][:40],
                "block_starts": [int(r.min()) for r in runs][:40], "share_of_shots": float(inb.mean()),
                "positional_agreement_inside_blocks": float(((x[inb] > c) == h[inb]).mean()),
                "hard1_fraction_inside": float(h[inb].mean()), "soft_above_threshold_fraction_inside": float((x[inb] > c).mean()),
                "counts_equal_per_block": [bool(h[r.min():r.max() + 1].sum() == (x[r.min():r.max() + 1] > c).sum()) for r in runs][:40]}
            print(key, name, q, out[f"{key}/{name}/q{q}"], flush=True)
save_json("A", "mismatched_shot_blocks", out)
