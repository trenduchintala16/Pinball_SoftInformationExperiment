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
