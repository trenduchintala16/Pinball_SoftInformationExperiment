# Phase 6 pre-registration

Written 2026-12-15, before any phase-6 experiment code was run (only package
API probes had been executed: ldpc 2.4.1 exposes BpDecoder with
update_channel_probs, SoftInfoBpDecoder and BpOsdDecoder; qldpc 0.2.6 can
generate a circuit-level memory experiment for BBCode [[72,12,6]], whose
SI1000 DEM at p = 1e-3 contains 216 two-detector no-observable time-like
mechanisms at merged probability 8.75e-3). Committed before Test A or Test B
produce any numbers. **Not revised after results come in.**

What had been seen before writing this: all phase 1-5 results (eta = 5 only),
including phase 3's oracle ceiling (20.7% of forwarded windows recoverable at
d = 15, p = 1e-3), phase 4b's B4x FPR sweep (+4.1-4.4 pp at FPR 3e-2, 93%
true), and the phase-2 upstream coverages. Nothing at any other eta.

## Numeric predictions

1. **Oracle-recoverable share of forwarded windows at p = 5e-4, eta = 20,
   d = 15** (restricted, k <= 3, correct class; readout error 1%):
   **45%** (range 30-60%). Reasoning: at eta = 5, p = 1e-3 it is 20.7%; the
   misread channel grows 4x against the same gate noise while total p halves,
   so misread-broken patterns displace multi-cluster data windows.
2. **Stage R gain there at FPR = 3%, f_hard = 0.5:** **+7 pp** (range 4-11).
   Reasoning: B4x at eta = 5 captured roughly half the oracle gap at FPR 3%
   with f_hard = 0; f_hard = 0.5 hides about half the misreads; the gap
   itself should be 2-4x larger.
3. **BP convergence, rotated surface code d = 7, p = 1e-3, eta = 5, hard DEM
   priors, min-sum parallel, max_iter = 50:** **60%** of shots converge
   (range 35-85% - plain BP on the loopy, degenerate surface-code DEM is
   known to be poor, but no number for this exact setup was known to us).
   Soft priors at f_hard = 0: **+3 pp** (range 0-10). At f_hard = 0.5 half
   of that.
4. **Second-stage (OSD) rate, [[72,12,6]] circuit-level, p = 1e-3,
   max_iter = 50, hard priors:** **12%** (range 4-35%). Soft-over-hard
   improvement factor at eta = 5, f_hard = 0.5: **1.25x** (range 1.0-1.8);
   at eta = 20: **1.5x** (range 1.1-2.5).

## Predicted verdicts (rules fixed in the task brief)

- **H-A: "moderate".** Expectation: R's gain at f_hard = 0.5, FPR <= 3%
  exceeds 6 pp somewhere above eta ~ 10-20, and the oracle share crosses 50%
  only near the 2% readout-error boundary or not at all, so the "major lever"
  conjunction narrowly fails; "minor everywhere" also fails. Expected regime
  statement: soft rescue matters from readout error ~ 0.5% up, at large d.
- **H-B: "moderate" on the BB code, driven by eta = 20; "weak" if only the
  surface code counted.** Expected: soft priors cut the BB second-stage rate
  by 1.15-1.5x at eta = 5 and more at eta = 20; on the surface code BP is so
  far from converging that priors move little.

## Notes fixed in advance

- All Test A comparisons at matched FPR on correct readouts (phase 4b
  lesson); thresholds computed analytically from the Gaussian model and
  verified by Monte Carlo in pytest.
- The synthetic soft model remains optimistic: its confidence also flags the
  non-readout share of the merged DEM time-like mechanism (reset/ancilla
  faults). Every Test A/B soft number is an upper bound in that respect, and
  is labelled `[syn f=x]`.
- B2 is circuit-level if the qldpc-generated experiment passes smoke tests
  (it did in the API probe); otherwise phenomenological with the label
  `[phenomenological]` and that switch will be reported, not hidden.
