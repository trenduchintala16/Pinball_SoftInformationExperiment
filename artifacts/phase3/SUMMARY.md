<!-- PHASE3:BEGIN -->

# Phase 3 (branch `unknown-stage`)

_All phase-3 experiments complete; generated 2026-12-03 15:39 PST by `summarize_phase3.py`._

Design: [docs/unknown_stage.md](docs/unknown_stage.md). Predictions and decision rules, fixed before launch: [docs/phase3_preregistration.md](docs/phase3_preregistration.md). All stage-R/U numbers use the synthetic soft-readout model unless marked calibrated (D5); f_hard = 0 is the optimistic extreme. Interpretation against the pre-registered rules is added by hand after all experiments finish.

## Assessment (hand-written 2026-12-03, after all of D1-D5 finished)

**Status.** All five experiments ran to their full shot targets. D3 ran 30 M shots in 1.37 h and D4 ran 2 M runs in 0.54 h, so neither hit its time cap. No step failed. **No conclusion below depends on a pending experiment.** The pre-registered best-U selection found **no** configuration that met the d = 7 safety constraint. D3-D5 therefore used the pre-registered fallback: u = 0.01, k_max = 2, use_R, tiebreak none.

**Labels.** `[syn f=x]` marks a number from the synthetic soft-readout model at f_hard = x. These numbers are optimistic. `[cal]` marks a number from the D5 calibrated model (mu = 2.512, f_hard = 0.5). Even that model's f_hard is a placeholder. Census and oracle numbers use ground truth and do not depend on confidence.

**Q1. What is forwarded at d = 15, p = 1e-3, and what is the ceiling?**
- Upstream forwards 60.3% of windows, matching phase 2's 60.75%.
- The largest window class is `multi_cluster` (38.7%, predicted >= 30%).
- After that come collision 14.5%, `other` 14.2%, and single_P_plus_misread 11.0%.
- Data-only chains are 9.0% and multi-misread or misread-multi patterns are 12.5%.
- At cluster level, `other` (23.2%) is entirely one misread plus one data error. The pre-registration guessed this residual was mostly a flag consumed by the edge primitive, but the split is 15.7% non-R shape and 7.5% edge-consumed, so that guess was wrong.
- **Oracle ceiling.** Un-flip only the true misreads, k <= 3, require the correct logical class:
  - This recovers 20.7% of forwarded windows, which is a coverage ceiling of **52.0%** against upstream's 39.7%.
  - The pre-registered prediction was 30-55%, so the ceiling is lower than predicted.
  - Removing the locality restriction or un-flipping every misread adds at most 0.1 pp.
  - k <= 1 alone reaches 17.2% of forwarded windows.
- **The misread route is nearly exhausted.** About 79% of forwarded windows at d = 15 contain no misread pattern that P1-P5 can absorb. These are mostly multi-cluster windows, collisions and data chains. R(0.001) alone already reaches 50.0% `[syn f=0]`, which closes 84% of the gap to the ceiling. At `[syn f=0.6]` R reaches 44.0%, closing 37% of the gap.

**Q2. Does stage U recover substantially more than R, safely?** Pre-registered verdict: **"more coverage, not safely."**
- **Coverage gain over R** at d = 15, p = 1e-3 (selected U vs R(0.001); both differences far above the resolution floor):

  | f_hard | U | R | gain | vs the 52.0% ceiling |
  |---|---|---|---|---|
  | 0 `[syn]` | 56.3% | 50.0% | +6.3 pp | above |
  | 0.3 `[syn]` | 53.1% | 46.7% | +6.4 pp | above |
  | 0.6 `[syn]` | 50.0% | 44.0% | +6.0 pp | 2.0 pp below |

  The two coverage conditions of the decision rule hold (>= 2 pp, and >= 25% of R's own gain).
- **The gain is not misread recovery.**
  - A misread-recovery method cannot exceed the oracle ceiling, yet U does at f_hard = 0 and 0.3.
  - Only 32-37% of U's applied unknown sets match the true misread set `[syn]`. For R the match rate is 90%.
  - The loosest grid point (u = 0.001, k = 3) reaches 64.5% `[syn f=0]`, 12.5 pp above the ceiling, with a true-set match rate of 16%.
  - U mostly finds false but locally consistent explanations. Their correctness depends on whether the implied timelike flips land in the right logical class.
- **The safety condition fails, and is resolved.**
  - At d = 7, p = 1e-3, f_hard = 0.6, pooled over 5.5 M shots, upstream makes 99 wrong windows.
  - R adds 11 new wrong windows. The selected U adds 1,201 (98 + 1,103).
  - The best of all 72 U configs is the strictest: u = 0.3, k = 1, no R. It still adds 38 new wrong windows, which is +38% over upstream and more than R's 11. It also covers less than R does: 92.8% vs 93.1%.
  - So no U threshold in the grid meets the safety constraint or even matches R's safety.
- **Zero-wrong counts at d >= 9 are not evidence of safety.** D2 found zero new wrong windows at d >= 9, but on only 100-300 k shots. The 95% upper bounds there are 1e-5 to 3e-5. D3 below is the real test.
- **R itself at d = 7.** With 5 M shots R(0.001) makes a small number of new wrong windows that is resolved from zero: 11 against upstream's 99, a rate of about 2e-6 per window `[syn f=0.6]`. Phase 2's statement that LER is unchanged at d <= 7 should be read as holding only at phase 2's sample sizes.
- **Other predictions.**
  - Tiebreak "confidence" changes nothing: there were 0 ambiguous windows.
  - At u = 0.01, k = 1 gives 78% of the k = 3 gain over R, and k = 3 adds 0.2 pp over k = 2. At u = 0.001, k = 3 adds 1.7-2.6 pp, so "k = 3 adds < 1 pp" holds only at the selected u.
  - Search cost is mean 4-11 candidates per searched window (the median was not recorded). The maximum is 1,654 subsets at k = 2, under the 2^12 limit.

**Q3. Safety at d = 11 and continuous operation.**
- **D3** (d = 11, p = 1e-3, 30 M shots, `[syn f=0.6]`):
  - Upstream makes 2 wrong windows, a rate of 6.7e-8.
  - **R adds 0.** Its 95% upper bound is **1.0e-7** per window, 300x tighter than phase 2's 3e-5. This meets the 3e-6 criterion and the 1e-7 stretch goal.
  - **U adds 21**, a rate of 7.0e-7 with 95% upper bound 1.0e-6. That technically passes the pre-registered 3e-6 criterion. But it is a resolved nonzero excess, about 10x upstream's own wrong count, against a predicted 0-3.
  - Only 31.6% of U's applied sets were the true misreads.
  - Bottom line: R inherits Pinball's self-protection at d = 11, and U does not.
- **D4** (d = 7, p = 1e-3, W = 5, `[syn f=0.6]`): continuous operation changed the picture substantially.
  - **Spliced frame (the specified carry-forward).** Every predecoder is much worse than continuous MWPM-only (8.9e-5): upstream 3.2e-4 (3.6x), R 3.3e-4 (3.8x), U 1.19e-3 (13.4x).
  - The excess comes from windowing, not from R or U. 98% of upstream's errors occur in runs that mix resolved and forwarded windows, as pre-registered.
  - **Raw-history fallback.** Upstream and R return to 1.04x MWPM-only. The cost is that the fallback ships the full history unless all five windows resolve, which happens in only 38-39% of runs. In the isolated evaluation, 92-93% of windows resolve.
  - **U fails the survival test under both evaluations.** Spliced: 11,864 errors vs upstream's 3,184. Raw fallback: 1,744 vs 919. Both differences are resolved. U is already 2.6x worse than upstream in the isolated evaluation.
  - **R vs upstream** is +4.7% spliced and +0.4% under raw fallback. The saved JSON has no paired discordant count, so the resolution floor cannot be applied exactly. The spliced difference would be unresolved only if almost every error run were discordant.
- **D5** (calibrated, `[cal]`):
  - U keeps 78% (d = 11) and 76% (d = 15) of its `[syn f=0]` coverage gain over upstream, above the predicted 40-70%.
  - That gain includes the false-explanation coverage: U_cal reaches 52.4% at d = 15, above the 52.2% ceiling.
  - At d = 11, U_cal makes 3 new wrong windows in 2 M shots. The Poisson 95% interval excludes zero, so the prediction "unresolved from zero" fails at d = 11. At d = 15 it makes 0 in 1 M.
  - R_cal adds no new wrong windows at either distance.

**Bottom line.**
- At d = 15, p = 1e-3, a misread-aware method can gain at most about 12 pp of coverage, from 39.7% to 52.0%. R already captures most of that at f_hard = 0 `[syn]`.
- Stage U's extra +6 pp comes mainly from accepting false explanations. U measurably creates wrong windows at d = 7 (every config tested) and at d = 11 (selected config; 21 in 30 M). Under continuous operation it is the worst variant.
- R(0.001) holds a 1e-7 bound at d = 11 `[syn f=0.6]`.
- Continuous operation with a spliced frame is a problem for every predecoder, upstream included. It needs a design fix, such as a raw-history fallback or overlapping windows, before any predecoder coverage figure translates into an LER-neutral bandwidth saving.

## D1. What is in the forwarded windows (`experiments/forwarded_census.py`)

Window-level label = lowest-order ground-truth explanation of the residual (definitions in `src/forwarded_census.py`). Fractions are of forwarded windows.

| d | p | shots | upstream cov | fwd | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | multi_cluster | capped (>8) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 300,000 | 95.37% | 4.6% | 16.3% | 25.5% | 15.8% | 0.9% | 3.4% | 9.0% | 27.0% | 2.2% | 0.00% |
| 11 | 0.0005 | 200,000 | 91.38% | 8.6% | 17.3% | 24.2% | 14.7% | 0.8% | 3.7% | 9.6% | 25.2% | 4.4% | 0.00% |
| 15 | 0.0005 | 100,000 | 78.38% | 21.6% | 17.6% | 22.0% | 12.6% | 0.7% | 3.6% | 9.0% | 23.3% | 11.3% | 0.00% |
| 9 | 0.001 | 300,000 | 83.46% | 16.5% | 14.2% | 22.1% | 13.9% | 1.5% | 6.0% | 10.9% | 23.4% | 8.0% | 0.00% |
| 11 | 0.001 | 200,000 | 70.64% | 29.4% | 14.4% | 20.3% | 11.4% | 1.3% | 5.8% | 10.8% | 20.6% | 15.4% | 0.00% |
| 15 | 0.001 | 100,000 | 39.73% | 60.3% | 11.0% | 14.5% | 8.1% | 0.9% | 4.5% | 8.0% | 14.2% | 38.7% | 0.28% |

Cluster-level classes (fraction of residual clusters) and the split of `other`:

| d | p | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | other: M1D1 1-flag (edge ate partner) | other: M1D1 non-R |
|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 16.7% | 26.2% | 16.1% | 0.9% | 3.4% | 9.2% | 27.5% | 14.5% | 13.0% |
| 11 | 0.0005 | 18.1% | 25.2% | 15.5% | 0.9% | 3.9% | 10.0% | 26.3% | 11.1% | 15.3% |
| 15 | 0.0005 | 19.7% | 24.8% | 14.0% | 0.8% | 4.0% | 10.2% | 26.5% | 8.4% | 18.1% |
| 9 | 0.001 | 15.4% | 24.0% | 15.1% | 1.6% | 6.4% | 11.9% | 25.5% | 13.7% | 11.8% |
| 11 | 0.001 | 16.8% | 24.0% | 13.5% | 1.6% | 6.8% | 12.8% | 24.4% | 10.7% | 13.7% |
| 15 | 0.001 | 17.9% | 23.4% | 13.3% | 1.5% | 7.3% | 13.4% | 23.2% | 7.5% | 15.7% |

**Oracle ceiling** (un-flip only TRUE misreads; recoverable AND in the correct logical class). Restricted = stage U's candidate region + weight cap (perfect-confidence ceiling of stage U). Fractions of forwarded windows; the coverage ceiling is upstream coverage plus those windows.

| d | p | restricted k<=1 | k<=2 | k<=3 | unrestricted k<=3 | un-flip all misreads | coverage ceiling (restricted k<=3) | size-0 decompositions |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 25.8% | 26.5% | 26.5% | 26.6% | 26.5% | 96.60% | 0 |
| 11 | 0.0005 | 26.8% | 27.6% | 27.7% | 27.7% | 27.6% | 93.76% | 0 |
| 15 | 0.0005 | 26.0% | 27.5% | 27.6% | 27.7% | 27.5% | 84.35% | 0 |
| 9 | 0.001 | 23.9% | 25.3% | 25.4% | 25.6% | 25.3% | 87.66% | 0 |
| 11 | 0.001 | 23.3% | 25.4% | 25.6% | 25.7% | 25.5% | 78.16% | 0 |
| 15 | 0.001 | 17.2% | 20.3% | 20.7% | 20.8% | 20.7% | 52.22% | 0 |

![census](artifacts/phase3/plots/d1_census.png)

## D2. Stage U sweep (`experiments/unknown_sweep.py`)

Synthetic confidence model (optimistic; read every row with its f_hard). Paired samples: upstream, R and U see identical windows, so `new wrong` = n_wrong(variant) - n_wrong(upstream) is exactly the wrong windows the variant created. Oracle ceiling = restricted k<=3, same samples.

**Selected best U** (pre-registered rule, `artifacts/phase3/best_u.json`): u = 0.01, k_max = 2, use_R = True, tiebreak = none -- source: fallback (no config met the d=7 safety constraint).

| d | p | f_hard | shots | upstream cov (wrong) | R(0.001) cov (new wrong) | selected U cov (new wrong, true%) | max-cov U with new wrong <= R's | oracle ceiling | U share of oracle gap |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.0 | 500,000 | 97.96% (1) | 98.34% (0) | 98.55% (11, 53%) | 98.39% [u=0.3 k=2 R=1 none] | 98.46% | 118% |
| 9 | 0.0005 | 0.0 | 300,000 | 95.35% (0) | 96.41% (0) | 96.82% (0, 50%) | 97.17% [u=0.001 k=2 R=1 none] | 96.62% | 116% |
| 11 | 0.0005 | 0.0 | 200,000 | 91.39% (0) | 93.47% (0) | 94.15% (0, 47%) | 94.82% [u=0.001 k=3 R=0 none] | 93.79% | 115% |
| 15 | 0.0005 | 0.0 | 100,000 | 78.31% (0) | 83.67% (0) | 85.24% (0, 47%) | 86.84% [u=0.001 k=3 R=1 none] | 84.36% | 115% |
| 7 | 0.0005 | 0.3 | 500,000 | 97.96% (1) | 98.23% (0) | 98.44% (2, 55%) | 98.39% [u=0.03 k=3 R=1 none] | 98.46% | 97% |
| 9 | 0.0005 | 0.3 | 300,000 | 95.35% (0) | 96.07% (0) | 96.54% (0, 53%) | 96.93% [u=0.001 k=3 R=0 none] | 96.62% | 93% |
| 11 | 0.0005 | 0.3 | 200,000 | 91.39% (0) | 92.80% (0) | 93.61% (0, 53%) | 94.34% [u=0.001 k=3 R=1 none] | 93.79% | 92% |
| 15 | 0.0005 | 0.3 | 100,000 | 78.31% (0) | 81.94% (0) | 83.84% (0, 51%) | 85.55% [u=0.001 k=3 R=1 none] | 84.36% | 91% |
| 7 | 0.0005 | 0.6 | 500,000 | 97.96% (1) | 98.11% (0) | 98.30% (9, 48%) | 98.15% [u=0.3 k=2 R=1 none] | 98.46% | 69% |
| 9 | 0.0005 | 0.6 | 300,000 | 95.35% (0) | 95.77% (0) | 96.19% (0, 47%) | 96.61% [u=0.001 k=3 R=0 none] | 96.62% | 66% |
| 11 | 0.0005 | 0.6 | 200,000 | 91.39% (0) | 92.25% (0) | 93.02% (0, 49%) | 93.79% [u=0.001 k=3 R=1 none] | 93.79% | 68% |
| 15 | 0.0005 | 0.6 | 100,000 | 78.31% (0) | 80.40% (0) | 82.25% (0, 47%) | 84.13% [u=0.001 k=3 R=1 none] | 84.36% | 65% |
| 7 | 0.001 | 0.0 | 500,000 | 92.45% (10) | 93.87% (1) | 94.98% (117, 40%) | -- | 94.30% | 136% |
| 9 | 0.001 | 0.0 | 300,000 | 83.53% (0) | 86.98% (0) | 89.15% (5, 37%) | 87.37% [u=0.3 k=3 R=1 none] | 87.75% | 133% |
| 11 | 0.001 | 0.0 | 200,000 | 70.69% (0) | 76.92% (0) | 80.46% (1, 37%) | 83.83% [u=0.001 k=2 R=0 none] | 78.11% | 132% |
| 15 | 0.001 | 0.0 | 100,000 | 39.25% (0) | 49.97% (0) | 56.26% (0, 35%) | 64.47% [u=0.001 k=3 R=1 none] | 51.98% | 134% |
| 7 | 0.001 | 0.3 | 500,000 | 92.45% (10) | 93.45% (0) | 94.63% (112, 39%) | -- | 94.30% | 117% |
| 9 | 0.001 | 0.3 | 300,000 | 83.53% (0) | 85.99% (0) | 88.31% (2, 38%) | 88.34% [u=0.003 k=1 R=0 none] | 87.75% | 113% |
| 11 | 0.001 | 0.3 | 200,000 | 70.69% (0) | 75.04% (0) | 78.92% (0, 37%) | 82.79% [u=0.001 k=2 R=1 none] | 78.11% | 111% |
| 15 | 0.001 | 0.3 | 100,000 | 39.25% (0) | 46.72% (0) | 53.12% (0, 37%) | 61.55% [u=0.001 k=3 R=1 none] | 51.98% | 109% |
| 7 | 0.001 | 0.6 | 500,000 | 92.45% (10) | 93.09% (0) | 94.18% (98, 32%) | -- | 94.30% | 93% |
| 9 | 0.001 | 0.6 | 300,000 | 83.53% (0) | 85.12% (0) | 87.31% (3, 33%) | 85.51% [u=0.3 k=3 R=1 none] | 87.75% | 90% |
| 11 | 0.001 | 0.6 | 200,000 | 70.69% (0) | 73.52% (0) | 77.22% (0, 30%) | 82.02% [u=0.001 k=3 R=1 none] | 78.11% | 88% |
| 15 | 0.001 | 0.6 | 100,000 | 39.25% (0) | 43.99% (0) | 49.99% (0, 32%) | 58.80% [u=0.001 k=3 R=1 none] | 51.98% | 84% |

Ablation at d = 15, p = 1e-3 (coverage %, new wrong in parentheses), u = 0.001 and u = 0.01:

| f_hard | u | use_R | k=1 none | k=2 none | k=3 none | k=2 confidence | ambiguous fwd (k=2) | mean candidates | mean / max brute cost (k=2) |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 | 0.001 | False | 55.03 (0) | 61.40 (0) | 64.01 (0) | 61.40 (0) | 0 | 11.3 | 84 / 1654 |
| 0.0 | 0.001 | True | 57.91 (0) | 62.67 (0) | 64.47 (0) | 62.67 (0) | 0 | 9.9 | 68 / 1379 |
| 0.0 | 0.01 | False | 51.74 (0) | 55.09 (0) | 55.90 (0) | 55.09 (0) | 0 | 5.4 | 23 / 562 |
| 0.0 | 0.01 | True | 54.35 (0) | 56.26 (0) | 56.65 (0) | 56.26 (0) | 0 | 4.6 | 18 / 407 |
| 0.3 | 0.001 | False | 53.45 (0) | 58.95 (0) | 61.21 (0) | 58.95 (0) | 0 | 10.8 | 79 / 1276 |
| 0.3 | 0.001 | True | 55.37 (0) | 59.79 (0) | 61.55 (0) | 59.79 (0) | 0 | 9.9 | 68 / 1276 |
| 0.3 | 0.01 | False | 49.67 (0) | 52.04 (0) | 52.61 (0) | 52.04 (0) | 0 | 4.9 | 20 / 379 |
| 0.3 | 0.01 | True | 51.60 (0) | 53.12 (0) | 53.44 (0) | 53.12 (0) | 0 | 4.4 | 17 / 277 |
| 0.6 | 0.001 | False | 51.84 (0) | 56.67 (0) | 58.62 (0) | 56.67 (0) | 0 | 10.4 | 74 / 1177 |
| 0.6 | 0.001 | True | 53.04 (0) | 57.12 (0) | 58.80 (0) | 57.12 (0) | 0 | 9.8 | 67 / 1541 |
| 0.6 | 0.01 | False | 47.32 (0) | 48.94 (0) | 49.27 (0) | 48.94 (0) | 0 | 4.5 | 17 / 326 |
| 0.6 | 0.01 | True | 48.82 (0) | 49.99 (0) | 50.22 (0) | 49.99 (0) | 0 | 4.2 | 16 / 326 |

D2x (d = 7, 5 M-shot safety supplement), new wrong windows vs upstream for R(0.001) and the selected U:

| p | f_hard | shots | upstream wrong | R new wrong | selected-U new wrong | selected-U coverage |
|---|---|---|---|---|---|---|
| 0.0005 | 0.0 | 5,000,000 | 10 | 0 | 85 | 98.57% |
| 0.0005 | 0.3 | 5,000,000 | 10 | 1 | 69 | 98.45% |
| 0.0005 | 0.6 | 5,000,000 | 10 | 0 | 66 | 98.32% |
| 0.001 | 0.0 | 5,000,000 | 89 | 9 | 1148 | 94.97% |
| 0.001 | 0.3 | 5,000,000 | 89 | 11 | 1079 | 94.57% |
| 0.001 | 0.6 | 5,000,000 | 89 | 11 | 1103 | 94.16% |

![coverage](artifacts/phase3/plots/d2_coverage_vs_d.png)

## D3. Safety at scale (`experiments/safety_at_scale.py`)

d = 11, p = 0.001, f_hard = 0.6, **30,000,000 shots** (1.37 h, shot target reached). U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| variant | coverage | wrong | new wrong vs upstream | 95% upper bound on new-wrong rate |
|---|---|---|---|---|
| upstream | 70.688% | 2 | -- | 2.43e-07 (total) |
| R | 73.477% | 2 | 0 | 9.99e-08 |
| U | 77.160% | 23 | 21 | 1.01e-06 |

U detail: {'applied': 1104652, 'true_frac': 0.31603527626800115, 'size_hist': [0, 922186, 182466, 0], 'capped': 130, 'max_brute_cost': 379}; R detail: {'rescues': 1142889, 'true_frac': 0.8996569220632975}.

## D4. Continuous operation (`experiments/continuous_ler.py`, `src/sliding_windows.py`)

d = 7, p = 0.001, W = 5, f_hard = 0.6: 2,000,000 continuous runs and 10,000,000 isolated windows. Per-logical-window LER (error counts in parentheses). *Spliced frame* = the specified carry-forward (resolved windows' corrections in the frame, MWPM on forwarded windows only); *raw fallback* = MWPM on the whole raw history if anything is forwarded.

| decoder | isolated | continuous, spliced frame | continuous, raw fallback | errors in mixed runs | coverage iso / cont |
|---|---|---|---|---|---|
| MWPM only | 1.19e-04 (1191) | 8.85e-05 (885) | same | -- | -- |
| upstream + MWPM | 1.24e-04 (1241) | 3.19e-04 (3184) | 9.19e-05 (919) | 3109 | 92.42% / 73.71% |
| R + MWPM | 1.25e-04 (1249) | 3.34e-04 (3335) | 9.23e-05 (923) | 3254 | 93.07% / 74.17% |
| U + MWPM | 3.26e-04 (3258) | 1.19e-03 (11864) | 1.74e-04 (1744) | 10921 | 94.15% / 76.13% |

![continuous](artifacts/phase3/plots/d4_continuous.png)

## D5. Calibrated readout model (`experiments/calibrated_unknown.py`)

Calibrated: mu = 2.512, f_hard = 0.5 (Ali et al.; f_hard is a placeholder). Same samples decoded with the invented model at f_hard = 0 and 0.6. U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| d | shots | upstream | R_cal | U_cal | R_inv_fh0 | U_inv_fh0 | R_inv_fh0.6 | U_inv_fh0.6 | oracle ceiling | U gain retained (cal / inv f_hard=0) |
|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 2,000,000 | 70.62% (0) | 74.02% (0) | 78.29% (3) | 76.79% (0) | 80.42% (3) | 73.44% (0) | 77.12% (1) | 78.02% | 78% |
| 15 | 1,000,000 | 39.53% (0) | 45.28% (0) | 52.39% (0) | 50.22% (0) | 56.37% (0) | 44.21% (0) | 50.27% (0) | 52.19% | 76% |

(cells: coverage (new wrong vs upstream; upstream cell shows its own wrong count))


<!-- PHASE3:END -->
