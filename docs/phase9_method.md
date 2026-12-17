# Phase 9 method notes

## Code brought in from other branches

Branch `soft-bits` was created from `results-summary-v2`, which already contains the phase 8 code (`real_soft/`).
The measurement-level pipeline and readout models of phases 4 and 4b live only on branch `trace-readout`. They
were brought in with

    git checkout trace-readout -- src/discriminators.py src/discriminators_b.py src/measurement_pipeline.py \
        src/predecoders_trace.py src/trace_readout.py src/trace_readout_b.py tests/test_phase4.py tests/test_phase4b.py

and are **unmodified** (`git diff trace-readout -- <those files>` is empty). Every other `src/` file they import
(`utils.py`, `predecoders.py`, `predecoders_rescue.py`) is identical on the two branches. The phase 4b trace
library for SI1000 p = 1e-3, T1 = 50 us is read from `cache/phase4b/` (gitignored; rebuilt by
`src/trace_readout_b.get_library_b` if missing). The phase 4/4b experiment scripts were not brought in;
`soft_bits/partB.py` has its own worker.

## Part A (real data): what is reused and what is new

- Reused unchanged from phase 8: data loading and measurement ordering (`real_soft/common.py`), readout fits
  (`real_soft/qec.py: fit_qubit, stored_threshold, leak_posterior`), the noise-model graph, the
  pairwise-correlation edge weights and the matcher construction (`real_soft/partC6_decode.py`).
- Edge rule per data group, taken from phase 8: `s8` (no resets) uses **replace** (the paper's literal rule,
  which reproduced the published soft numbers); `s8r` (with resets) uses **combine**
  (p_edge = p_soft(1 - p_other) + p_other(1 - p_soft)), because phase 8 found the literal rule worse than hard
  decoding there. The other rule is run for the reference variants only.
- Baseline definitions. "Hard" is phase 8's headline hard decoder: matching on the circuit-noise graph
  (p = 0.03). "Full soft" is per-shot weights from the plain Gaussian model on the pairwise-correlation graph.
  Because the two use different graphs, a **matched zero-bit control** is also reported: the same graph and
  rule as the soft decoder, with every readout of a qubit given that qubit's average misassignment
  probability.
- Train and test: shots are split in half by file order after dropping the reordered-buffer shots found in
  phase 8. Thresholds, cluster fits, pairwise graph weights, quantizer edges and level weights come from the
  first half; all reported numbers are from the second half. In-sample runs (fit and evaluate on the same half)
  measure the train-test difference.
- Quantizers: `soft_bits/quantizers.py`. A k-bit quantizer has 2^k levels per side of the threshold; the
  level weight is the mean model misassignment probability of the fitting readouts in that level.

## Part B (simulation)

- Readout models: `GaussianFHardReadout` (new, in `soft_bits/partB.py`) applies the phase 1-3 synthetic
  Gaussian model (`src/soft_readout.py`) per measurement inside the phase 4 pipeline; `TraceD0Readout` reads
  the phase 4b library (boxcar discriminator D0, analog value = boxcar sum, confidence = the library's
  calibrated P(misread)).
- Soft MWPM uses the phase 8 method (PyMatching edge replacement per shot). Soft matchers hold the X-detector
  component of the circuit DEM graph only; a matched control (constant confidence must reproduce hard decoding
  shot for shot) is asserted on every 50th chunk.
- Only X-ancilla readouts are re-weighted. Final data-qubit readouts are decoded hard by every decoder.
- At d = 9 only, covered windows that hard MWPM decodes correctly are soft-decoded at a rate phi = 0.1 and
  weighted by 1 / phi (all forwarded windows and all hard-MWPM failures are always soft-decoded).
