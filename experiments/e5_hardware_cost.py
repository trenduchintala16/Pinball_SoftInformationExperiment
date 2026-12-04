'''
Phase 4, E5: analytic hardware cost of each discriminator, plus the
raw-trace data rate. No simulation. This is input to the SFQ hardware
argument, not a costing.

Per discriminator and qubit: operations per sample (adds, multiply-
accumulates, compares, table lookups), amortized end-of-window work, state
bits, and latency in samples. Assumptions (stated in the output):
- N = T_RO / dt = 105 samples per readout, one projected (1D) channel.
  A raw IQ stream doubles the sample rate figures.
- Sample width b = 8 or 12 bits. Filter weights w = 8 bits. Accumulators
  need b + w + ceil(log2 N) bits.
- D2 (exact path-sum) with Gamma_up = 0 has H = N + 2 hypotheses: |0>,
  |1> without decay, and |1> decaying in one of the N sample intervals.
  Each hypothesis accumulates y . u_h (one MAC per hypothesis per sample).
  End of window: H table-lookup exponentials (log-sum-exp) and H adds.
- D2f (two-state forward-backward) must buffer the trace for the backward
  pass, so its latency is about 2N.
- D3 (CUSUM, K sub-windows): one add per sample; at each sub-window
  boundary one multiply and one add; at the end of the window K - 1
  (shift, subtract, compare) for the change score, a compare against H,
  two sign checks, and one LUT lookup for the confidence.
Data rates: raw traces = qubits x (1 / dt) x b, peak during the readout
window, and averaged over a QEC cycle of t_cycle (default 1 us; duty
cycle T_RO / t_cycle). Pinball's input is one bit per ancilla per round.
Its output to the decoder is that times the forwarded fraction. In the
rotated surface code about half of all qubits are ancillas
(d^2 - 1 of 2 d^2 - 1).

Usage: python3 e5_hardware_cost.py
'''

import argparse
import math
from os import path

import phase4_common as C


def costs(N=105, K_list=(4, 8), b=12, w=8):
    acc = b + w + math.ceil(math.log2(N))
    H = N + 2
    rows = []
    rows.append({
        "disc": "D0 boxcar", "adds_per_sample": 1, "macs_per_sample": 0,
        "compares_per_sample": 0, "lut_per_sample": 0,
        "end_of_window": "1 compare (sign), 1 LUT or multiply (confidence)",
        "ops_per_sample_amortized": 1 + 2 / N,
        "state_bits": b + math.ceil(math.log2(N)),
        "rom_bits": 0, "latency_samples": N + 1})
    rows.append({
        "disc": "D1 matched", "adds_per_sample": 0, "macs_per_sample": 1,
        "compares_per_sample": 0, "lut_per_sample": 0,
        "end_of_window": "1 compare, 1 LUT or multiply",
        "ops_per_sample_amortized": 1 + 2 / N,
        "state_bits": acc, "rom_bits": N * w, "latency_samples": N + 1})
    rows.append({
        "disc": "D2 hmm (exact path-sum)", "adds_per_sample": 0,
        "macs_per_sample": H, "compares_per_sample": 0, "lut_per_sample": 0,
        "end_of_window": f"{H} LUT exp + {H} adds (log-sum-exp), "
                         "2 compares",
        "ops_per_sample_amortized": H + (2 * H + 2) / N,
        "state_bits": H * acc, "rom_bits": H * N * w,
        "rom_note": "templates; post-ring-up decay templates are shifts of "
                    "one relaxation shape, so the ROM compresses to ~2N w",
        "latency_samples": N + math.ceil(math.log2(H)) + 1})
    rows.append({
        "disc": "D2f hmm2 (2-state fwd-bwd)", "adds_per_sample": 4,
        "macs_per_sample": 2 * 2 + 4, "compares_per_sample": 0,
        "lut_per_sample": 2 * 2,
        "end_of_window": "normalize, 1 compare; herald needs 2 more "
                         "running sums",
        "ops_per_sample_amortized": 4 + 8 + 4 + 2 / N,
        "state_bits": N * b + 4 * 16, "rom_bits": N * w,
        "latency_samples": 2 * N + 1})
    for K in K_list:
        rows.append({
            "disc": f"D3 cusum K={K}", "adds_per_sample": 1,
            "macs_per_sample": 0, "compares_per_sample": 0,
            "lut_per_sample": 0,
            "end_of_window": f"{K} mult + {K} add at sub-window ends; "
                             f"{K - 1} shift+sub+compare, 1 compare vs H, "
                             f"2 sign checks, 1 LUT",
            "ops_per_sample_amortized": 1 + (2 * K + 3 * (K - 1) + 4) / N,
            "state_bits": (K + 1) * acc, "rom_bits": K * w + 256 * 8,
            "rom_note": "K weights + 256-entry confidence LUT (8-bit)",
            "latency_samples": N + math.ceil(math.log2(K)) + 2})
    return rows


def data_rates(n_qubits_list=(1000, 10000), dt_ns=4.0, bits=(8, 12),
               T_RO=420.0, t_cycle_ns=1000.0, forwarded_frac=None,
               soft_bits=(1, 4, 1)):
    out = []
    fs = 1e9 / dt_ns
    duty = T_RO / t_cycle_ns
    for nq in n_qubits_list:
        n_anc = nq // 2
        syn_rate = n_anc * 1e9 / t_cycle_ns
        row = {"qubits": nq, "ancillas_approx": n_anc,
               "syndrome_rate_bps": syn_rate}
        for b in bits:
            peak_all = nq * fs * b
            row[f"raw_trace_peak_bps_all_{b}bit"] = peak_all
            row[f"raw_trace_avg_bps_ancillas_{b}bit"] = n_anc * fs * b * duty
            row[f"raw_over_syndrome_{b}bit"] = n_anc * fs * b * duty / \
                syn_rate
        hb, cb, hrb = soft_bits
        row["soft_output_bps"] = syn_rate * (hb + cb + hrb)
        row["soft_output_bits_per_readout"] = hb + cb + hrb
        if forwarded_frac is not None:
            row["pinball_output_bps"] = syn_rate * forwarded_frac
        out.append(row)
    return out


def fmt_rate(x):
    for u, s in ((1e12, "Tb/s"), (1e9, "Gb/s"), (1e6, "Mb/s")):
        if x >= u:
            return f"{x / u:.2f} {s}"
    return f"{x:.0f} b/s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E5"))
    ap.add_argument("--t_cycle_ns", type=float, default=1000.0)
    a = ap.parse_args()
    fn = path.join(a.outdir, "hardware_cost.json")
    res = {"assumptions": {"N": 105, "dt_ns": 4.0, "T_RO_ns": 420.0,
                           "weight_bits": 8, "t_cycle_ns": a.t_cycle_ns,
                           "channels": "1 (projected); IQ doubles raw rates",
                           "soft_output": "hard bit + 4-bit confidence + "
                                          "1-bit herald per readout"},
           "costs_b12": costs(b=12), "costs_b8": costs(b=8),
           "data_rates": data_rates(t_cycle_ns=a.t_cycle_ns)}
    C.atomic_write_json(fn, res)
    lines = ["| discriminator | adds/sample | MACs/sample | LUT/sample | "
             "amortized ops/sample | state bits (b=12) | latency (samples) "
             "| end of window |", "|---|---|---|---|---|---|---|---|"]
    for r in res["costs_b12"]:
        lines.append(f"| {r['disc']} | {r['adds_per_sample']} | "
                     f"{r['macs_per_sample']} | {r['lut_per_sample']} | "
                     f"{r['ops_per_sample_amortized']:.2f} | "
                     f"{r['state_bits']} | {r['latency_samples']} | "
                     f"{r['end_of_window']} |")
    lines += ["", "| qubits | syndrome rate | raw traces, peak, 8 bit | "
              "raw, peak, 12 bit | raw (ancillas, cycle avg, 12 bit) / "
              "syndrome | soft output (6 b/readout) |",
              "|---|---|---|---|---|---|"]
    for r in res["data_rates"]:
        lines.append(
            f"| {r['qubits']} | {fmt_rate(r['syndrome_rate_bps'])} | "
            f"{fmt_rate(r['raw_trace_peak_bps_all_8bit'])} | "
            f"{fmt_rate(r['raw_trace_peak_bps_all_12bit'])} | "
            f"{r['raw_over_syndrome_12bit']:.0f}x | "
            f"{fmt_rate(r['soft_output_bps'])} |")
    md = path.join(a.outdir, "hardware_cost.md")
    with open(md + ".tmp", "w") as f:
        f.write("\n".join(lines) + "\n")
    import os
    os.replace(md + ".tmp", md)
    C.log("E5 written:\n" + "\n".join(lines))


if __name__ == "__main__":
    main()
