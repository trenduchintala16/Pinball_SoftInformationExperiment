# Phase 3 pre-registration

**Written 2026-12-03, before the phase-3 experiments (D1-D5) were
launched and before any of their output existed.** Not to be revised
after results arrive. Deviations go in RESULTS.md as deviations.

Disclosure of what had already been seen: smoke runs at d = 5 and
d = 7, p = 1e-3, 20 000 shots each (pipeline checks, not results), plus
two smoke diagnostics. (i) At d = 9 the census "other" class is entirely
one misread plus one data error with a non-R residual. (ii) In
continuous operation, predecoder + MWPM is several times worse than
MWPM-only at d = 5 and 7, entirely from runs mixing resolved and
forwarded windows. (iii) The d = 7, 20 k-shot smoke sweep table: U's
audited true-misread fraction falls from ~94% at u = 0.3 to ~50% at
u = 0.001 / k = 2, with wrong windows rising from 0 to 18 (upstream
0). That is statistically thin, but it suggests loose thresholds are
unsafe. Prediction Q3b below is informed by (ii). The Q2 predictions
were drafted before (iii) and were deliberately NOT revised after it.

## Resolution floor (applies to every comparison)

- R and U act only on windows upstream forwards, and all variants are
  decoded on paired samples. So `n_wrong(variant) - n_wrong(upstream)`
  is exactly the number of NEW wrong windows the variant creates, and it
  is >= 0. Safety statements use that count, with a Poisson 95% upper
  bound (3/N when it is zero).
- A coverage difference between two variants on the same samples is
  **resolved** only if it exceeds 2 x sqrt(discordant windows) / N.
  Otherwise it is reported as unresolved, without a direction.
- Wrong-count differences whose Poisson 95% interval includes 0 are
  unresolved.
- Every confidence-dependent number carries its f_hard (and the
  "synthetic, optimistic" label). The calibrated model is D5.

## Q1. Census (D1), d = 15, p = 1e-3

- Upstream forwards ~60% of windows (phase 2: 60.75%).
- At least 30% of forwarded windows contain two or more independent
  residual clusters (`multi_cluster`).
- Cluster level: `single_P_plus_misread` 15-35%; `chain2 + chain3plus`
  15-35%; `collision` 10-30%; misread-involving multi-error
  (`misread_multi + multi_misread`) 10-25%; `other` 10-30% (mostly one
  misread plus one data error whose moved flag the edge primitive
  consumed).
- Oracle ceiling, restricted to U's candidate region with the weight
  cap, k <= 3, correct-class only: 30-55% of forwarded windows.
  Unrestricted is at most 10 pp higher.
- Fewer than 3% of forwarded windows exceed the residual-weight cap of 8.

## Q2. Stage U (D2)

- **Decision rule, "substantially more than R".** Take the best U
  configuration under the selection rule (below). At d = 15,
  p = 1e-3, f_hard = 0.6 its coverage must exceed R(t = 0.001)'s by
  >= 2 pp AND by >= 25% of R's own gain over upstream, AND its new
  wrong windows at d = 7, p = 1e-3, f_hard = 0.6 must not exceed R's
  by a resolved amount. If all three hold, "yes". If the coverage
  condition holds but safety does not, "more coverage, not safely". If
  the coverage difference is unresolved, "no".
- Prediction: yes, with U's extra gain over R at d = 15, p = 1e-3 of
  +3 to +8 pp at f_hard = 0 and +1.5 to +5 pp at f_hard = 0.6. This is
  60-85% of the oracle-restricted ceiling's gap at f_hard = 0.
- k_max = 1 delivers most of the gain, and k_max = 3 adds < 1 pp at
  d = 15. The tiebreak="confidence" variant differs from "none" by
  < 0.5 pp, because ambiguous windows are rare.
- Search cost: median candidates per searched window <= 15; worst-case
  brute-force cost at k_max = 2 below 2^12 subsets.

**Best-U selection rule (used by D3-D5)**, implemented in
`experiments/select_best_u.py`. Among all 72 U configurations: safety
constraint = wrong-window count at d = 7, p = 1e-3, f_hard = 0.6
<= upstream's on the same samples, pooled over D2 (500 k shots) and the
D2x supplement (5 M shots at d = 7). This supplement is a pre-registered
addition: at 500 k shots upstream has only ~9 wrong windows, too few
for the constraint to mean anything. Objective = maximum coverage at
d = 11, p = 1e-3, f_hard = 0.6 (the D3 operating point). Ties go to
smaller k_max, then larger u, then tiebreak "none", then use_R False.
If nothing is feasible: fallback u = 0.01, k_max = 2, use_R, "none".

## Q3. Safety at scale (D3) and continuous operation (D4)

- **D3, d = 11, p = 1e-3, f_hard = 0.6.** Upstream wrong windows
  ~1e-7 to 1e-6 per window (a handful in 30 M shots). New wrong windows
  for R and for best-U: 0-3 each. Decision: "safe at d = 11 to a bound
  10x tighter than phase 2" if the 95% upper bound on the new-wrong
  rate is <= 3e-6 (phase 2's bound was 3e-5). Stretch goal (reported,
  not required): <= 1e-7.
- **D4 (Q3b), d = 7, p = 1e-3, W = 5, f_hard = 0.6.** With the
  spliced Pauli frame (the specified carry-forward), the continuous
  per-window LER of EVERY predecoder, upstream included, exceeds
  continuous MWPM-only by >= 2x, and the excess sits in runs mixing
  resolved and forwarded windows. This is a property of independent
  windowing and not of R or U. With the raw-history fallback it is
  within 1.3x of MWPM-only. Decision: U "survives continuous operation"
  if U's continuous per-window LER is within the resolution floor of
  upstream's under BOTH evaluations.
- **D5.** Calibrated (mu = 2.512, f_hard = 0.5) U keeps 40-70% of
  its invented-model f_hard = 0 coverage gain at d = 11 and 15 (R kept
  ~55% in phase 2), with new wrong windows unresolved from zero.
