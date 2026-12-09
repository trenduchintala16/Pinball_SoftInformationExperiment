# Phase 5 pre-registration

Written 2026-12-09, before any phase-5 code existed and before any phase-5
sample was drawn. The only data seen so far are phase 1-3 results and a
timing probe that printed upstream forwarded fractions on 300 shots per
distance. Committed before D1-D7. Not to be edited afterwards; the
assessment in RESULTS.md compares against this file.

Definitions are in `docs/cluster_definitions.md`. Unless stated, numbers
are for the upstream residual at d = 15, p = 1e-3, `g_link = 2`, time-edge
rule on.

## Numeric predictions

| # | quantity | prediction | range counted as "confirmed" |
|---|---|---|---|
| P1 | share of residual flags in clusters of at most 4 flags, d = 15 | 85% | 75-93% |
| P2 | D1 structural ceiling at (k = 4, g = 3): share of forwarded windows fully decodable locally | 28% | 18-40% |
| P2b | same with the time-edge rule off (sensitivity) | 68% | 55-82% |
| P3 | partial forwarding data ratio vs upstream, m = 1, with address overhead, d = 15 | 4% (25x less) | 2-7% |
| P3b | partial forwarding changes the outcome vs whole-window forwarding | in 0.1-1% of forwarded windows at d = 15; end-to-end LER resolved worse than upstream + MWPM at d = 7 | |
| P4 | LocalDecode coverage gain at d = 15, best eligible (k, g) | +27 pp (39.7% -> ~67%) | +18 to +36 pp |
| P4b | LocalDecode gain at (k = 4, g = 3), d = 15 | +17 pp | +10 to +24 pp |
| P5 | LocalDecode new wrong windows at d = 7, p = 1e-3, (k = 4, g = 2), paired discordant `b` | rate 3e-5 per window (5-50 in 500k); resolved from zero | |
| P5b | same at g = 3 | 0-2 in 500k; not resolved from zero | |
| P6 | Seam control, closed cuts (each window alone on the full graph): per-window LER vs continuous MWPM | at least 10x worse (point guess 3e-3 vs 8.9e-5) | >= 10x |
| P6b | Seam control, open cuts (extra control, time-boundary edges at cuts) | 1.5-3x worse than continuous MWPM | |
| P7 | Cost: mean brute-force operations per window at d = 15, k = 4 | under 100 | |

## Reasoning behind the predictions (so a miss can be diagnosed)

- **P1.** Pinball removes every adjacent pair, so the residual is mostly
  endpoints of 2-step chains (two flags 2 hops apart: one cluster of 2) and
  lone flags from a 2-step chain into the boundary.
- **P2 / P4.** The time-edge rule dominates. At g = 3, 6 of 16 rounds are
  edge rounds; with about 2 clusters per forwarded window, about 0.39 of
  windows have every cluster interior, before the size and isolation
  cuts. At g = 2, 4 of 16 rounds are edge rounds.
- **P5.** Fixed-g isolation is not a proof of exactness
  (cluster_definitions.md). At d = 7 a 3-step chain through the middle of
  the patch leaves two lone flags 3 hops apart, each 2 hops from an
  opposite boundary. They are separate 2-isolated clusters; decoded alone
  each goes to its own boundary (total 4 > 3), which is a logical error
  the full decoder does not make. At g = 3 the equivalent configuration
  does not fit in a d = 7 patch.
- **Expected consequence at d = 11.** The same configuration with a
  4-step chain exists for g = 3. Estimated `b` rate 2e-7 to 2e-6 per
  window. So the D5 safety test at g <= 3 is expected to be marginal or to
  fail; g = 4 should pass but covers little at d = 11.
- **P6.** Phase 3's spliced frame decodes all forwarded windows *jointly*
  in one MWPM call. Decoding every window alone cuts every pattern that
  straddles a cut into two lone flags, each sent to its own spatial
  boundary. Space-time diagonal edges crossing a cut near the middle
  column send the two halves to opposite boundaries. That is a first-order
  event (one fault), so the per-window LER should be far above continuous
  MWPM, and above phase 3's spliced Pinball (3.2e-4).

## Predicted answers

- Q1: small clusters dominate (P1), but a large share sit within g rounds
  of a time edge.
- Q2: partial forwarding cuts data by more than 10x; the outcome changes
  in a small but resolved share of windows.
- Q3: LocalDecode gains double-digit coverage at d = 15; it is not exact at
  g = 2 for small d.
- Q4: cost is tens of operations per window for k <= 4.
- Q5: yes, windowing without overlap is itself much worse; the phase-3
  penalty is not caused by the predecoder.
- Predicted verdict: **weak or moderate**, not strong. LocalDecode alone
  stays under 2x because of the time-edge rule; Hybrid reaches the data
  reduction but is expected to fail the d = 11 bound.

## Measures fixed in advance

- **New wrong windows, two readings, both reported everywhere.**
  - *Gross* (phase-3 convention): windows the variant resolves locally,
    which the matched baseline forwarded, and whose outcome is wrong.
  - *Paired* `b`: windows where the variant's end-to-end outcome is wrong
    and the matched baseline's end-to-end outcome (baseline + MWPM) is
    right. `c` is the reverse.
- **Primary reading for the decision rule: paired `b`.** The stated
  hypothesis is "decoding a cluster alone gives the same answer as the
  full decoder", so the yardstick is the full decoder. A locally resolved
  window that MWPM would also get wrong is not harm caused by the
  mechanism. The verdict under the gross reading is stated next to it.
- **Upper bound:** one-sided 95% Clopper-Pearson bound on the rate per
  window (all windows in the denominator). Zero events in n windows gives
  3.0/n.
- **For Hybrid** there is no "resolved locally" unless every cluster
  qualifies, so its safety measure is paired `b` of its end-to-end outcome.
- **"Not resolved from zero" (D4 selection):** at each of d = 7 and d = 9
  (both p), the two-sided exact sign test of `b` against `c` has p > 0.05.
  Among (k, g, strict) settings passing at all four points, with the
  time-edge rule on, the best is the one with the highest coverage at
  d = 15, p = 1e-3; ties go to smaller g, then smaller k, then non-strict.
  If none passes, the fallback is the setting with the smallest summed
  `b - c`, and that is reported as a failed selection.
- **Best m (D4):** the smallest m in {0, 1, 2} at which at least 99% of
  clusters have their matched paths inside the forwarded region at every
  grid point; if none, m = 2. (The outcome does not depend on m in this
  model; see cluster_definitions.md.)
- **Resolution floor.** A difference between two variants on paired
  samples is "resolved" only if the exact sign test on the discordant
  counts gives p < 0.05. Unresolved differences get no direction.
- **Matched baselines.** Upstream-residual variants are compared with
  upstream Pinball + MWPM on the same shots. `[syn f=0.6]` variants are
  compared with Pinball + R + MWPM on the same shots.

## Decision rule

Evaluated on the upstream residual, time-edge rule on.

- **Strong lever** if some LocalDecode or Hybrid setting cuts forwarded
  data at d = 15, p = 1e-3 by at least 2x relative to upstream, with new
  wrong windows at d = 11 (D5) bounded below 3e-7.
- **Weak lever** if the reduction is under 1.3x or safety fails.
- Otherwise **moderate**.
- "Forwarded data" for LocalDecode is the forwarded fraction times the
  window size; for Hybrid it is the region bits including address
  overhead.
- D5 evaluates the whole (k, g, strict) grid on the same shots, so "some
  setting" is a search over 48 settings; the verdict sentence must say
  which setting it rests on and whether that setting was the pre-selected
  best.
