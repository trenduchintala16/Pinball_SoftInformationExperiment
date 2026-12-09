## Assessment (hand-written 2026-12-09, after all of D1-D7 finished)

**Status.** All seven experiments ran to their full shot targets. Nothing failed, nothing was dropped or reduced, and D5 reached 20 M shots in 0.63 h, well inside its 1.5 h cap. Total compute was about 46 core-hours (59 minutes of wall time on 47 workers; D5 alone was 29 core-hours). **No conclusion below rests on a failed or reduced experiment.** Predictions are in `docs/phase5_predictions.md`, committed before any phase-5 code or data existed. Of 12 numeric predictions, 6 were confirmed (P2, P2b, P3, P4b, P6, P7) and 6 missed (P1, P3b, P4, P5, P5b, P6b).

**Verdict (decision rule): WEAK lever.** No LocalDecode or Hybrid setting that resolves any window at d = 11 keeps new wrong windows below 3e-7; the only settings under the bound (g = 6, 1.10x at d = 15) pass vacuously, because at g = 6 every round of a d = 11 window is a time-edge round and nothing is decoded. The verdict is the same under the paired reading and the gross reading. The predicted verdict was "weak or moderate, not strong".

**Labels.** `[syn f=0.6]` marks numbers that use stage R with the synthetic soft-readout model at f_hard = 0.6. Everything else is the upstream residual and uses no confidence information. Unless stated: p = 1e-3, g_link = 2, time-edge rule on.

**Three definitions to keep in mind when reading the numbers.**
- *b* = windows where the variant's final answer is wrong and upstream Pinball + MWPM, on the same shot, is right. This is harm the mechanism adds.
- *Strict* = a cluster is decoded locally only if its matched path stays within radius r of its own flags (r = g, or r = g/2 rounded down).
- *Joint residual* = Pinball's corrections plus one ideal MWPM decode of everything Pinball left. It is the best any residual-only mechanism can do.

### Q1. How are residual flags grouped?

- **Almost entirely in tiny clusters.** At d = 15, **99.9%** of residual flags are in clusters of at most 4 flags (37% lone flags, 60% pairs, 2.7% in clusters of 3-4). At g_link = 3 it is 99.2%. Prediction P1 was 85% (range 75-93%): **missed, on the low side.** The picture after R is the same: 99.9% `[syn f=0.6]`.
- A forwarded d = 15 window holds 2.75 residual flags in 1.87 clusters on average. Mean cluster: 1.47 flags, 0.49 rounds long, under one lattice step wide.
- **Separation is the weak point, not size.** At d = 15 only 62.5% of clusters are more than 3 hops from the next cluster and 54% more than 4. 31% of forwarded windows contain two clusters within 3 hops of each other. The median distance to the nearest other cluster is 4 hops.
- **The time edges cost a lot.** 28% of clusters at d = 15 lie within 2 rounds of the window's first or last round (40% of forwarded windows contain one); at g = 4 it is 53%. At d = 7 it is 55% even at g = 2.
- 22% of clusters at d = 15 are within 2 hops of the spatial boundary (61% at d = 7).
- **Structural ceiling** (share of forwarded windows where every cluster is g-isolated with at most k flags), d = 15: 59.7% at (k = 4, g = 2), **33.9% at (k = 4, g = 3)**, 24.0% at g = 4, 9.4% at g = 6. With the time-edge rule off: 99.96%, 68.7%, 63.3%, 58.0%. P2 predicted 28% (18-40%) and P2b 68% (55-82%): **both confirmed.** k barely matters: k = 2 already gives 58.6% of the 59.7%.

### Q2. Partial forwarding

- **Data.** Sending each cluster with a 1-hop margin and one address per cluster costs **3.0%** of upstream's traffic at d = 15 (33x less); with no margin 1.4%, with a 2-hop margin 7.4%. A plain list of flag addresses costs 1.8%. P3 predicted 4% (2-7%): **confirmed.** The saving shrinks at small d: 14% at d = 7 (m = 1).
- **The margin carries no information.** What is sent is the residual, and the margin bits are zeros by construction, so the decoded outcome is identical for m = 0, 1, 2. The margin only determines whether the decoder's matched paths fit inside the region sent: 0% of clusters at m = 0, 58% at m = 1, 69% at m = 2 (d = 15). No m reached the pre-registered 99%, so D4 used m = 2 by rule.
- **The outcome is not unchanged. It is badly worse.** Partial forwarding changes the logical outcome in **5.6%** of forwarded windows at d = 15 (P3b predicted 0.1-1%: **missed by an order of magnitude**; its second half, "resolved worse at d = 7", held). End-to-end logical error rate per window, same shots:

  | d | full MWPM | upstream + MWPM | joint residual | partial fwd, g_link = 3 | partial fwd, g_link = 2 |
  |---|---|---|---|---|---|
  | 7 (500k) | 1.0e-4 | 1.1e-4 | 2.0e-3 | 2.2e-3 | 7.3e-3 |
  | 9 (300k) | 2.0e-5 | 2.0e-5 | 1.5e-3 | 3.0e-3 | 1.7e-2 |
  | 11 (20M, D5) | 3.4e-6 | 3.4e-6 | 6.1e-4 | 3.8e-3 | 1.8e-2 |
  | 15 (100k) | 0 seen | 0 seen | 1.7e-4 | 6.8e-3 | 3.4e-2 |

- **Two separate causes, both measured.**
  1. *Pinball's kept corrections.* Even the joint residual decode adds 12,125 errors in 20 M windows at d = 11, against 67 for MWPM (b / c = 12,125 / 34). Upstream never pays this, because any leftover flag makes it discard its corrections and forward the raw window. Keeping the corrections of a window that did not fully resolve is unsafe in itself. In the individual shots inspected (d = 5), the pattern was Pinball's greedy pairing of two flags that belonged to different errors, leaving a lone flag behind; this was seen in examples, not counted in bulk.
  2. *Decoding clusters independently.* This adds another 344,000 errors on top (356,569 in total at d = 11) and grows with d. A lone flag decoded alone can only go to the boundary. The strict locality test removes nearly all of this (Q3).
- Results after R are the same within a few percent `[syn f=0.6]`.

### Q3. Local exact decoding

- **Coverage gain is large on paper.** Non-strict LocalDecode equals the structural ceiling exactly (16 of 16 point/track pairs match D1 count for count). At d = 15: +36.1 pp at g = 2 (39.5% -> 75.6%, traffic 2.48x lower), +20.5 pp at g = 3 (1.51x), +14.5 pp at g = 4 (1.32x), +5.7 pp at g = 6 (1.10x). P4b predicted +17 pp at (k = 4, g = 3), range 10-24: **confirmed** (+20.5). P4 predicted +27 pp (18-36) for the best eligible setting: **missed**; the setting the rule selected gains +14.2 pp, and the settings that reach +27 pp or more are the unsafe non-strict ones.
- **It is not exact, at any distance tested.** Non-strict LocalDecode(k = 4, g = 2) makes b = **1,317** new errors in 500k windows at d = 7 (2.6e-3 per window). P5 predicted 3e-5: **right direction, wrong by 90x.** At g = 3 it is 182, against a predicted 0-2 (P5b): **missed.** The mechanism named in the pre-registration (two lone flags that the full decoder pairs with each other, each sent to its own boundary) is real but far more common than estimated, and the pre-registration did not anticipate cause 1 above at all.
- **Fixed-g isolation does not make the local answer equal the full decoder's.** At d = 15, g = 2, the local answer agrees with full MWPM on only 95.4% of resolved windows; 98.97% at g = 3; 99.77% at g = 4; 100% at g = 6 (5,711 windows, 0 errors).
- **The strict test is what buys safety.** At d = 15 (100k shots): strict r = g at g = 2 keeps +26.1 pp (1.76x) with b = 0; strict r = g/2 at g = 3 keeps +16.8 pp (1.38x) with b = 0. But zero in 100k only bounds the rate below 3e-5.
- **At d = 11 with 20 M shots (D5), every setting that decodes anything fails the 3e-7 bound:**

  | LocalDecode setting (k = 8) | coverage gain | b in 20 M | rate | differs from joint residual |
  |---|---|---|---|---|
  | g = 2, non-strict | +16.5 pp | 174,661 | 8.7e-3 | 174,767 |
  | g = 2, strict r = g | +13.4 pp | 1,648 | 8.2e-5 | 1,862 |
  | g = 2, strict r = g/2 | +10.8 pp | 364 | 1.8e-5 | 129 |
  | g = 3, strict r = g/2 | +7.4 pp | 60 | 3.0e-6 | 1 |
  | g = 4, strict r = g/2 (selected, k = 6) | +5.4 pp | 176 | 8.8e-6 | 375 |
  | g = 6, any | 0 | 0 | vacuous | 0 |

  For scale, MWPM itself makes 67 errors in these 20 M windows (3.4e-6) and upstream Pinball makes 0 wrong windows.
- **The best setting hits the floor set by Pinball's corrections.** At (g = 3, strict r = g/2), 59 of the 60 new errors are windows where the local answer equals the joint residual answer. Better local decoding cannot remove them; they come from cause 1.
- **The pre-registered selection rule was too lenient.** It picked LocalDecode(k = 6, g = 4, strict r = g/2) because b / c = 4 / 0 at d = 9 does not reach p < 0.05 on a sign test, and at d = 7 that setting resolves nothing (g = 4 makes every round a time-edge round). D5 then showed the same setting is clearly unsafe at d = 11 (176 / 0). A count threshold would have been the right rule.
- With the time-edge rule off (valid for isolated windows only) coverage is much higher (d = 15: 81% at g = 3, 75% at g = 6) and b is correspondingly larger (527 and 5 in 100k). These settings were never eligible.
- `[syn f=0.6]`: the same pattern on top of R. Selected setting at d = 11: 207 new errors in 20 M against the Pinball + R baseline.

### Q4. Cost per window

- Brute-force matching of a k-flag cluster takes 2, 5, 12, 31, 84, 245, 756, 2,479 additions-plus-comparisons for k = 1..8.
- Because clusters are tiny, k hardly matters. At d = 15: mean **2.8 operations per window** at k = 4 (2.6 at k = 2, 2.85 at k = 8), 99th percentile 15, with 0.81 clusters decoded per window on average (99th percentile 4). At d = 11: mean 0.86, 99th percentile 7. P7 predicted under 100: **confirmed, by a wide margin.**
- Raising k from 4 to 8 changes only the worst case (maximum 50 -> 247 at d = 15). 99% of decoded clusters have 1 or 2 flags.
- Not counted: finding the clusters, the isolation test and the strict locality test, which need the matched path.

### Q5. Seam control

| arm (d = 7, W = 5, 2 M runs, same samples) | per-window LER | vs continuous MWPM |
|---|---|---|
| continuous MWPM | 8.72e-5 | 1.0x |
| upstream Pinball, raw-history fallback | 8.92e-5 | 1.02x |
| upstream Pinball, spliced frame | 3.09e-4 | 3.5x |
| **MWPM window by window, no predecoder, closed cuts** | **1.42e-2** | **163x** |
| MWPM window by window, open cuts (extra) | 3.38e-2 | 388x |

- The three phase-3 arms reproduce on new samples (phase 3: 8.85e-5, 9.19e-5, 3.19e-4).
- **Yes: window-by-window MWPM with no predecoder is far worse than continuous MWPM**, by a factor of 163. P6 predicted at least 10x: **confirmed** (the point guess of 3e-3 was 5x too low).
- **The phase-3 penalty is caused by cutting the history into windows that cannot see each other, not by the predecoder.** With no predecoder at all the damage is 46x larger than Pinball's. Pinball's spliced frame is milder only because phase 3 decodes all forwarded windows jointly in one MWPM call across the cuts; 3,025 of its 3,089 errors are in runs that mix resolved and forwarded windows.
- P6b (open cuts 1.5-3x worse) **missed badly**: open cuts are the worst arm. A lone flag next to a cut is more likely a pattern crossing the cut than a boundary data error, so the decoder closes it at the cut and misses every boundary error in those rounds.
- Limitation: neither control uses overlapping or buffered windows, which is how windowed decoders are normally built. That was not tested.

### Bottom line

- The hypothesis is half right. Leftover flags do sit in tiny clusters (99.9% in clusters of at most 4 flags) and decoding them costs almost nothing (about 3 operations per window).
- The other half fails. Small and g-isolated does not mean "decoding it alone gives the full decoder's answer", for two reasons: lone flags get sent to a boundary instead of to their partner, and Pinball's own corrections in a window that did not fully resolve are not trustworthy.
- The strict locality test removes the first problem. The second sets a floor near 3e-6 per window at d = 11, the same size as MWPM's entire error rate there and ten times the 3e-7 bound.
- Partial forwarding of the residual saves 30x in data at d = 15 and raises the logical error rate by orders of magnitude. It is not usable as specified.
