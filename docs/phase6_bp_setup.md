# Phase 6 Test B: what the installed packages provide, and what was used

Checked before writing any Test B code (2026-12-15).

## ldpc 2.4.1

Provides (package exports): `BpDecoder`, `BpOsdDecoder`, `BpLsdDecoder`,
`BeliefFindDecoder`, `UnionFindDecoder`, `SoftInfoBpDecoder`,
`SinterBpOsdDecoder`.

- `BpDecoder(pcm, error_channel=..., max_iter, bp_method="minimum_sum",
  ms_scaling_factor, schedule="parallel" | "serial", ...)`: BP over an
  arbitrary binary parity-check matrix. Exposes `converge` (did the output
  reproduce the syndrome), `iter` (iterations used; BP stops at
  convergence), `log_prob_ratios`, and **`update_channel_probs(vec)`** --
  per-shot channel-probability updates, which is exactly what the soft
  arms need. **Used** with min-sum, ms_scaling_factor = 0.625, parallel
  schedule, max_iter = 50; iteration caps {5, 10, 20, 50} are evaluated
  from `iter` (exact, because BP halts at convergence, so for any cap >=
  iter the output equals the final output, and for cap < iter the shot is
  non-converged at that cap).
- `BpOsdDecoder(..., osd_method="OSD_0")`: BP + ordered-statistics
  fallback. **Used** as Test B2's second stage (OSD-0; higher OSD orders
  were not needed for the comparison and cost more). The second stage
  receives the same per-shot channel as its BP arm.
- `SoftInfoBpDecoder(pcm, error_channel, max_iter, ms_scaling_factor,
  cutoff, sigma)`: the soft-syndrome BP of Raveendran et al.
  (arXiv:2205.02341): min-sum with modified check-node rules that take a
  soft syndrome (per-check log-likelihood ratios) and a serial schedule.
  **Used** as the third arm in B2, with the measurement-error columns
  REMOVED from the space-time matrix (they are what the soft syndrome
  replaces; keeping them would double-count measurement noise). The
  per-detector LLR is built from the two ancilla readouts whose XOR forms
  the detector: sign from the hard detector bit, magnitude = min of the
  two readouts' |LLR| (the box-plus/min approximation); the final,
  data-derived detector round gets a large fixed magnitude (25).
- `ckt_noise` (sinter/stim integration): not used (we drive stim and the
  DEM directly, like every other phase).

## qLDPC 0.2.6

- `qldpc.codes.BBCode(orders, poly_a, poly_b)`: bivariate bicycle codes.
  **Used**: `BBCode({x: 6, y: 6}, x^3 + y + y^2, y^3 + x + x^2)` =
  [[72, 12, 6]] (verified: 72 qubits, dimension 12).
- `qldpc.circuits.get_memory_experiment(code, basis=X, num_rounds,
  noise_model)`: builds a full stim memory experiment with detectors and
  observables. **Used** with num_rounds = 6 and `SI1000NoiseModel(p)`,
  p = 1e-3: 252 detectors (36 X checks x 7 detector rounds), 12
  observables, 504 measurements. So B2 is **circuit-level, not
  phenomenological** (the task's fallback was not needed).
- Readout rescaling: the same `src/readout_scaled.rescale_readout_noise`
  used in Test A rewrites the three argument-carrying measurement
  instructions (`MX(5p)`) of the generated circuit to eta * p. Verified:
  the 216 two-detector no-observable DEM mechanisms (the time-like
  measurement pairs, detector spacing exactly 36 = one round) move from
  merged probability 8.753e-3 (eta = 5) to 2.364e-2 (eta = 20) at
  p = 1e-3, i.e. by the readout term under the XOR-combination rule, while
  the mechanism list and footprints stay fixed.

## Decoding problems

- **B1 (rotated surface code d in {5, 7, 9})**: the project's own SI1000
  circuit (src/utils.generate_stim_circuit) with readout rescaled
  (src/readout_scaled.py), DECOMPOSED detector error model restricted to
  the X-detector rows (metadata d2s keys; same DEM, mechanism ids,
  sampler and ground truth as phases 1-5). H[x-det, mech], L[obs, mech],
  priors = DEM probabilities. Second stage: pymatching MWPM built from
  the same H and log-likelihood weights (the restricted decomposed DEM is
  graph-like). "Convergence" = BP output reproduces the syndrome = the
  BP predecoder's coverage.
- **B2 ([[72,12,6]] circuit-level)**: raw (non-decomposed) DEM as the BP
  hypergraph (hyperedges up to 6 detectors; BP is schedule-identical, OSD
  handles the rest). Logical outcome = all 12 observables.
- **Soft priors (both)**: per shot, each pure-measurement (time-like
  readout) mechanism's prior is replaced by XOR(conf, p_rest), where conf
  is the readout's confidence-of-misread from the synthetic Gaussian model
  (src/soft_readout.sample_confidences, mu = -Phi^-1(eta p)) and
  p_rest = (p_mech - p_ro) / (1 - 2 p_ro) deconvolves the non-readout
  share of the merged DEM probability (p_ro = eta p). Final data-readout
  flips keep their DEM priors (their mechanisms carry observables and are
  not modelled by the per-ancilla confidence machinery; documented
  limitation, same as phases 1-5). f_hard in {0, 0.5}.

## Known limitations (fixed before running)

- The synthetic confidence also "sees" the non-readout share of the
  merged time-like mechanism, so soft arms are optimistic upper bounds
  (`[syn]`), exactly as in phases 1-3.
- B1's e2e logical error rates at d = 9 come from 200k shots (few errors);
  the d = 7 point uses 1M shots. B2's OSD is OSD-0.
- The soft-syndrome arm changes the decoding problem (measurement noise
  implicit instead of explicit columns); it is reported as its own arm,
  not as a drop-in comparison to the other two.
