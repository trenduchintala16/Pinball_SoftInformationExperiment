'''
Phase 2, Part C: rerun the best Part B (rescue) point and the best
Part A (edge-gate) point with a readout model calibrated from published,
measured parameters instead of invented ones.

Calibration source: Ali et al., "Reducing the error rate of a
superconducting logical qubit using analog readout information",
arXiv:2403.00706, Phys. Rev. Applied 22, 044031 (2024). Surface-13
device (QuTech):
- average single-shot readout assignment error eps_RO = 1.2% (their
  Appendix A / Sec. II). The paper fits two/three-Gaussian readout PDFs
  (their Fig. 2c, Appendix E.1) but reports NO numeric means/sigma/SNR,
  so the Gaussian separation is derived from the stated assignment
  error (approximation, noted).
- NO quantitative split between SNR-limited and relaxation-limited
  readout error is reported, so f_hard = 0.5 is used AS A PLACEHOLDER,
  per the task. A rough physics estimate supports it: readout
  integration 420 ns with average T1 = 23 us gives a |1>-decay
  probability during the first half of the integration window of
  ~210 ns / 23 us ~ 0.9%; averaged over the two states ~0.45%, i.e.
  ~0.4 of eps_RO = 1.2% is relaxation-limited. 0.5 is therefore the
  right order, not just a convention.

Model: f_hard_cal = 0.5; the SNR-limited misassignment is
eps_snr = eps_RO * (1 - f_hard_cal) = 0.6%, and mu_cal = -ndtri(0.006)
~ 2.512 (vs the invented model's mu = -ndtri(5p), e.g. 2.576 at
p = 1e-3, 2.807 at p = 5e-4: the calibrated readout is LESS
discriminating, and on top of that half the misreads carry no signal).

The Stim measurement-error channel is kept at SI1000's 5p rather than
scaled to 1.2%: the measured device is a d = 3 hardware experiment
whose physical rates sit far above the simulated SI1000 regime, and
rescaling the circuit's flip probability would change the decoding
problem itself (and all comparisons to upstream Pinball and phase 1).
What Part C imports from hardware is the *quality of the analog
signal* (mu_cal, f_hard_cal), applied to the misreads the SI1000
circuit actually produces. The resulting inconsistency -- the circuit
flips at 5p while Phi(-mu_cal)*(1-f_hard) corresponds to 0.6% -- is
deliberate and documented.

Usage:
  python3 calibrated_rerun.py -d 7 -e 0.001 --rescue-t 0.01 --edge-z 1.0 -n 2000000
Outputs JSON into ../artifacts/calibrated/.
'''

import argparse
import json
import pickle
import time
from math import floor
from multiprocessing import Pool
from os import cpu_count, makedirs, path
import sys

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '../')))

import numpy as np
from scipy.special import ndtri

from src import utils
from src.ground_truth import build_ground_truth
from src.instrumented_detail import DetailedPinball
from src.predecoders_rescue import PinballSoftRescue
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))

EPS_RO = 0.012          # Ali et al., Appendix A: average assignment error
F_HARD_CAL = 0.5        # placeholder (no published SNR/T1 split); see above
MU_CAL = float(-ndtri(EPS_RO * (1.0 - F_HARD_CAL)))


class Args:
    def __init__(self, distance, error_rate, num_shots, rescue_t, edge_z,
                 seed):
        self.distance = distance
        self.error_rate = error_rate
        self.num_shots = num_shots
        self.rescue_t = rescue_t
        self.edge_z = edge_z
        self.seed = seed


def sim(args: Args):
    d = args.distance
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)

    circuit = utils.generate_stim_circuit(distance=d,
                                          error_rate=args.error_rate,
                                          num_rounds=d)
    dem = circuit.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=args.seed)
    rng = np.random.default_rng(args.seed + 1)
    mu_inv = mu_for_error_rate(args.error_rate)

    with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        d2s = pickle.load(f)
    gt = build_ground_truth(d, d)

    base = PinballSoftRescue(d, R, rescue_threshold=1.0)
    rescuer = PinballSoftRescue(d, R, rescue_threshold=args.rescue_t)
    edge_inv = DetailedPinball(d, R, edge_z_threshold=args.edge_z)
    edge_cal = DetailedPinball(d, R, edge_z_threshold=args.edge_z)

    # variants: (key) -> [n_complex, n_wrong, rescues, rescues_true]
    keys = ["upstream", "rescue_inv0", "rescue_cal", "edge_inv0", "edge_cal"]
    stats = {k: np.zeros(4, dtype=np.int64) for k in keys}
    n_windows = 0

    chunk = max(64, min(2000, 20_000_000 // max(gt.num_errors, 1)))
    remaining = args.num_shots
    while remaining > 0:
        n = min(chunk, remaining)
        remaining -= n
        det, obs, errs = sampler.sample(shots=n, return_errors=True)
        syn = utils.generate_syndromes_array(det, d2s, d, R).reshape(n, R, -1)

        for s in range(n):
            n_windows += 1
            window = syn[s]
            if not np.any(window):
                continue
            obs_flip = bool(obs[s][0])
            misread = gt.misread_measurements(np.flatnonzero(errs[s]))
            conf_inv, absz_inv = sample_confidences(
                rng, d, num_syn, misread, mu_inv, f_hard=0.0)
            conf_cal, absz_cal = sample_confidences(
                rng, d, num_syn, misread, MU_CAL, f_hard=F_HARD_CAL)

            def tally(key, cx, wrong, rescues=0, rescues_true=0):
                st = stats[key]
                st[0] += cx
                st[1] += wrong
                st[2] += rescues
                st[3] += rescues_true

            # upstream base (also the rescue starting point)
            work = window.copy()
            base_corr, base_cx = base.decode_batch(work)
            base_wrong = (not base_cx) and base.is_logical_error(
                None, base_corr, obs_flip)
            tally("upstream", bool(base_cx), base_wrong)

            # rescue variants on the residual
            for key, conf in (("rescue_inv0", conf_inv),
                              ("rescue_cal", conf_cal)):
                if not base_cx:
                    tally(key, False, base_wrong)
                    continue
                resid = work.copy()
                corr = base_corr.copy()
                rescuer.set_confidences(conf)
                rescuer.reset_log()
                rescuer._stage_r(resid, corr)
                nr = len(rescuer.rescues)
                nt = sum(any((a, t) in misread for (a, t) in h)
                         for _, _, h, _ in rescuer.rescues)
                cx = bool(np.any(resid))
                wrong = (not cx) and rescuer.is_logical_error(
                    None, corr, obs_flip)
                tally(key, cx, wrong, nr, nt)

            # edge-gate variants (full decode each)
            for key, dec, absz in (("edge_inv0", edge_inv, absz_inv),
                                   ("edge_cal", edge_cal, absz_cal)):
                dec.set_absz(absz)
                dec.reset_log()
                corr, cx = dec.decode_batch(window.copy())
                wrong = (not cx) and dec.is_logical_error(
                    None, corr, obs_flip)
                tally(key, bool(cx), wrong)

    return n_windows, stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--distance", type=int, required=True)
    parser.add_argument("-e", "--error_rate", type=float, required=True)
    parser.add_argument("--rescue-t", type=float, required=True)
    parser.add_argument("--edge-z", type=float, required=True)
    parser.add_argument("-n", "--num_shots", type=int, default=2_000_000)
    parser.add_argument("-o", "--output_dir",
                        default=path.join(REPO_ROOT, "artifacts",
                                          "calibrated"))
    a = parser.parse_args()

    num_threads = cpu_count() - 1
    print(f"cpu_count() = {cpu_count()}, using {num_threads} workers; "
          f"eps_RO={EPS_RO}, f_hard_cal={F_HARD_CAL}, mu_cal={MU_CAL:.3f} "
          f"(invented mu at p={a.error_rate}: "
          f"{mu_for_error_rate(a.error_rate):.3f})")
    t0 = time.time()
    build_ground_truth(a.distance, a.distance)

    per = floor(a.num_shots / num_threads)
    ss = np.random.SeedSequence(abs(hash(("cal", a.distance, a.error_rate)))
                                % (2 ** 32))
    seeds = ss.generate_state(num_threads)
    thread_args = [Args(a.distance, a.error_rate,
                        per + (a.num_shots % num_threads
                               if t == num_threads - 1 else 0),
                        a.rescue_t, a.edge_z, int(seeds[t]))
                   for t in range(num_threads)]

    with Pool(num_threads) as pool:
        results = pool.map(sim, thread_args)

    n = sum(r[0] for r in results)
    out = {"distance": a.distance, "error_rate": a.error_rate,
           "rescue_threshold": a.rescue_t, "edge_z_threshold": a.edge_z,
           "num_shots": n, "eps_RO": EPS_RO, "f_hard_cal": F_HARD_CAL,
           "mu_cal": MU_CAL,
           "runtime_seconds": round(time.time() - t0, 1), "variants": {}}
    for key in ["upstream", "rescue_inv0", "rescue_cal", "edge_inv0",
                "edge_cal"]:
        st = np.sum([r[1][key] for r in results], axis=0)
        cxn, wrn, rs, rst = (int(x) for x in st)
        simple = n - cxn
        out["variants"][key] = {
            "coverage_pct": 100.0 * simple / n,
            "l1_accuracy_pct": 100.0 * (1 - wrn / max(simple, 1)),
            "wrong_rate": wrn / n, "n_wrong": wrn, "n_complex": cxn,
            "bandwidth_reduction": n / max(cxn, 1),
            "rescues_per_window": rs / n,
            "rescue_true_frac": rst / max(rs, 1),
        }
        v = out["variants"][key]
        print(f"{key:12s}: cov {v['coverage_pct']:7.3f}%  acc "
              f"{v['l1_accuracy_pct']:9.5f}%  wrong {wrn:6d}  bw "
              f"{v['bandwidth_reduction']:7.2f}x  rescues/win "
              f"{v['rescues_per_window']:.4f} (true "
              f"{100 * v['rescue_true_frac']:.1f}%)")

    makedirs(a.output_dir, exist_ok=True)
    fname = path.join(a.output_dir,
                      f"d={a.distance}_e={a.error_rate:.4f}.json")
    with open(fname, "w") as f:
        json.dump(out, f, indent=2)
    print(f"written {fname}")


if __name__ == "__main__":
    main()
