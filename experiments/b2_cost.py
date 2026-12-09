'''
Phase 4b, B2: cost of each discriminator per readout (analytic).

Conventions follow phase-4 E5 (b = 12-bit samples, N = 105 samples of
4 ns, 420 ns window). Counts are per READOUT:
  adds       accumulator additions (including sub-window sums, prefix sums)
  MACs       multiply-accumulates (one multiplier use each)
  compares   comparisons (decision, herald, max search, flag)
  lookups    table lookups (confidence table, exp/log in log-sum-exp)
  state bits registers that must be held during the window (streaming
             implementation: one accumulator per running quantity)
  multipliers  multipliers needed if work is spread evenly over the window
             at the sample clock (ceil(MACs / N)); this is what sets area
             and power in the fridge
  latency    clock cycles (4 ns) after the last sample until hard bit,
             flag and herald are valid: pipelined multiply (2) where a MAC
             is in the last step, plus the depth of the final compare /
             log-sum-exp tree

D2c-K: K + 2 hypotheses (Gamma_up = 0). Each hypothesis accumulator takes
one MAC per sub-window: (K + 2) K MACs. Log-sum-exp over the two state
groups: K + 2 lookups and adds (exact) or K + 2 compares (max-log).
D2: N + 2 hypotheses x N samples.
'''
import argparse
from math import ceil, log2
from os import path

import phase4b_common as B

N, BITS = 105, 12


def acc_bits(n_terms, extra=0):
    return BITS + ceil(log2(n_terms)) + extra


def rows():
    out = []
    a = acc_bits(N)
    out.append(dict(name="D0", desc="boxcar", adds=N, macs=0, compares=2,
                    lookups=0, state_bits=a, latency=1))
    out.append(dict(name="D1", desc="matched filter", adds=0, macs=N,
                    compares=2, lookups=0, state_bits=a + 8, latency=3))
    for K in (4, 8):
        # N sample adds, K weight multiplies, K prefix adds, (K-1) x
        # (shift-subtract + running max compare), |P_K|, herald compare,
        # 2 sign checks, final sign, flag compare (per herald group)
        out.append(dict(name=f"D3K{K}", desc=f"CUSUM, K = {K}",
                        adds=N + K + (K - 1) + 1, macs=K,
                        compares=(K - 1) + 1 + 2 + 1 + 1, lookups=1,
                        state_bits=a + K * (a + 8),
                        latency=2 + ceil(log2(K)) + 2))
    for K in (8, 16, 32):
        H = K + 2
        out.append(dict(name=f"D2cK{K}", desc=f"Bayes on {K} sub-sums",
                        adds=N + H, macs=H * K, compares=3, lookups=H,
                        state_bits=a + H * (a + 12),
                        latency=2 + ceil(log2(H)) + 2))
    H = N + 2
    out.append(dict(name="D2", desc="exact Bayes (path sum)", adds=H,
                    macs=H * N, compares=3, lookups=H,
                    state_bits=H * (a + 12),
                    latency=2 + ceil(log2(H)) + 2))
    for r in out:
        r["ops_total"] = r["adds"] + r["macs"] + r["compares"] + r["lookups"]
        r["ops_per_sample"] = r["ops_total"] / N
        r["multipliers"] = ceil(r["macs"] / N) if r["macs"] else 0
        r["latency_ns"] = 4 * r["latency"]
    base = out[0]["ops_total"]
    for r in out:
        r["ops_vs_D0"] = r["ops_total"] / base
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B2"))
    a = ap.parse_args()
    rs = rows()
    B.atomic_write_json(path.join(a.outdir, "cost.json"),
                        {"N": N, "sample_bits": BITS, "rows": rs})
    lines = ["| discriminator | adds | MACs | compares | lookups | ops/"
             "readout | x D0 | multipliers | state bits | latency after "
             "window |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rs:
        lines.append(f"| {r['name']} ({r['desc']}) | {r['adds']} | "
                     f"{r['macs']} | {r['compares']} | {r['lookups']} | "
                     f"{r['ops_total']} | {r['ops_vs_D0']:.1f} | "
                     f"{r['multipliers']} | {r['state_bits']} | "
                     f"{r['latency']} cycles ({r['latency_ns']} ns) |")
    with open(path.join(a.outdir, "cost.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
