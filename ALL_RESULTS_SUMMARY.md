# Pinball_FalsePositive: consolidated results, phases 1-5

Written 2026-12-15. Reader: a computer architect, not a QEC specialist. Every number is labelled with its phase, experiment, code distance d, physical error rate p, and readout model:
`[syn f=x]` = synthetic Gaussian soft readout, f_hard = fraction of misreads carrying no analog signal (f=0 is the optimistic extreme); `[cal]` = model calibrated to the one published device number (readout error 1.2%, f_hard = 0.5 placeholder); `[trace T1=x, Dk, FPR=y]` = physical time-resolved readout traces with qubit lifetime T1, discriminator Dk, soft veto at matched false-alarm rate y; `[device]` = trace model at device-calibrated 1.2% readout error. Where a number appears, it was checked against the JSON under `artifacts/` on its branch; no RESULTS.md/JSON disagreement was found. Phase 4b supersedes phase 4 (see "Claims withdrawn"). **Phase 5 finished: all seven experiments (D1-D7) ran to full shot targets; nothing is partial.** The one validation failure in the whole project (phase 4's trace pipeline, z = -3.5 at d = 11) was root-caused to a 2.5%-high readout library and fixed in phase 4b (z = -0.1); phase-4 absolute coverages are superseded by 4b's.

Vocabulary. Pinball is a tiny cryogenic predecoder for surface-code quantum error correction: each *window* (d+1 measurement rounds of *syndromes*, the parity-check bits) it either resolves with local pattern-matching or *forwards* whole to the room-temperature decoder (MWPM, minimum-weight perfect matching — the reference exact decoder). *Coverage* = share of windows resolved locally; *traffic/bandwidth reduction* = total windows / forwarded windows. Fidelity is reported two ways, never merged: *wrong windows* = windows Pinball resolved itself and got wrong, per window; *LER* = end-to-end logical error rate with MWPM behind the predecoder, vs MWPM alone. A *misread* is a measurement whose recorded bit is flipped; *soft information/confidence* is an analog quality score per readout.

## Executive summary

- **Q1 (conservative use):** gating Pinball's primitives on readout confidence removes 10-30% of wrong windows at d <= 7 and ~20-40% of its LER excess at d = 3-5, nothing at d >= 7 where Pinball is already accurate; a better readout discriminator alone is worth more (-8% to -34% MWPM LER) than any gate.
- **Q2 (aggressive use):** rescuing forwarded windows on a misread hypothesis safely buys +3 to +4.4 pp of coverage at d = 15 at honest false-alarm rates (0 new wrong windows in 20 M at d = 11); every push beyond that (stage U, threshold-0 rescue, phase-4's 49%-FPR operating point, local decoding) bought coverage by silently accepting wrong local answers.
- **Q3 (where fidelity goes):** Pinball's own mis-resolutions die out with distance (rate slope ~ d^-8; < 2.4e-7 by d = 11) and its LER excess shrinks from +17% (d = 3) to +5% (d = 7); the only large fidelity loss found is windowed operation itself (3.5x LER with a spliced frame), which hits even MWPM-without-predecoder 163x.
- **Q4 (forwarded fraction):** coverage follows exp(-c · d^3.3 · p^2) (two faults landing close together anywhere in the d^3 spacetime volume); it predicts the paper's 1.08x at d = 21, p = 1e-3; forwarded windows are dominated by multi-cluster residue that no misread fix reaches, and the two aggressive remedies tried (partial forwarding, local decoding) are unsafe or weak.
- **Q5 (the computation):** the datapath really is near-minimal — 3-gate leaf cells, ~4,000 gates and ~1 KB of flip-flops at d = 21, < 0.05 mm^2, <= 0.56 mW — so the remaining levers are architectural: pipeline-register count, activity-proportional clocking, and above all the forwarded-data energy, which at d = 21, p = 1e-3 we estimate at ~20x the predecoder's own low-power draw.

---

## Q1. Soft information used conservatively (stopping Pinball from acting)

**Conclusion:** confidence gates buy a 10-30% wrong-window reduction only where wrong windows are already rare and harmless (d <= 7), recover at most ~40% of Pinball's LER excess at d = 3-5 and none at d >= 7, and backfire at d = 3; a better discriminator with no gate at all is the stronger conservative lever.

| gate | best effect on wrong windows | coverage cost | at f_hard = 0.6 | calibrated |
|---|---|---|---|---|
| time-like (phase 1, t = 0.001) `[syn f=0]` | -21% at d = 5, p = 1e-3 (56->44); -7% at d = 3 | < 1.3 pp | not run | not run |
| edge (phase 2A, z ~ 1-1.5) `[syn]` | -11% at d = 3-5, -13% at d = 5, p = 5e-4 | 0.3-1.0 pp | -6% | benefit gone at d = 7, survives at d = 5 `[cal]` |
| bulk space-like (phase 2A, z = 0.5) `[syn]` | **-30%** at d = 5-7, p = 1e-3 (360->253 at d = 5) | ~0.1 pp | -13% | not run |

- LER recovery (phase 1 exp 3, paired, t = 0.001, `[syn f=0]`): the time-like gate closes 29-38% of Pinball's LER excess at d = 3 (all p), 19-25% at d = 5 (p >= 5e-4), 0% at d = 5, p = 2e-4 (where the excess is largest, +65%), and ~50%-within-noise at d = 7 while costing 1.3-4.7 pp of coverage there. No end-to-end LER run exists for the edge/bulk gates (wrong windows only) — a caveat, not an oversight: wrong windows at d >= 7 are at the 1e-5 level, so the LER effect is unmeasurable at feasible shots.
- Readout-quality dependence: gate benefits shrink roughly linearly in (1 - f_hard); the bulk gate's -30% becomes -13% at f_hard = 0.6 and the edge gate's -11% becomes -6%. Under `[cal]` (f_hard = 0.5) the edge gate's accuracy benefit at d = 7 vanishes entirely (phase 2C: 31 vs 35 wrong in 2 M, gate costs 1.8 pp coverage).
- Where it backfires and why: at d = 3 the bulk gate makes things *worse* (1444 -> 1486+ wrong at z = 0.5, `[syn f=0]`): every blocked pair falls through to the edge primitive (at d = 3 every ancilla is an edge ancilla), which "resolves" it with a wrong correction at 100% coverage. Fully disabling the time-like primitive is also strictly worse than stock Pinball (62 vs 56 wrong at d = 5): the primitive, false positives included, is a net win.
- **Discriminator alone, no gate, no rescue** (phase 4b B3, `[trace, p = 1e-3]`): replacing boxcar integration (D0: average the readout signal, threshold it) with the exact Bayesian discriminator (D2) cuts the misread rate 0.50% -> 0.30% at T1 = 20 us, 0.50% -> 0.45% at T1 = 50 us, and with it MWPM-only LER by **-34% / -8% / -10%** at T1 = 20/50/100 us (d = 7) and upstream Pinball coverage at d = 15 from 38.4% -> 47.2% (T1 = 20) or 39.3% -> 41.1% (T1 = 50). This needs no change to Pinball at all, and D2cK8 (the Bayesian model on 8 partial sums) delivers nearly all of it at ~2x boxcar hardware cost (phase 4b B6).

**One sentence:** conservative gating buys a real but small accuracy polish at d <= 5, nothing from d = 7 up — if you want fidelity from soft information, spend it on the discriminator, not on vetoing Pinball.

## Q2. Soft information used aggressively (letting Pinball act more often)

**Conclusion:** stage R (rescue a forwarded window when its leftover flags match a known pattern-plus-one-misread shape and the implicated readout looks suspicious) safely buys +3 to +4.4 pp of coverage at d = 15, p = 1e-3 at honest false-alarm rates (97-93% of rescues have a real misread behind them; 0 new wrong windows in 20 M at d = 11 `[trace T1=50, FPR=1e-2]`); every mechanism that gained more — stage U, threshold-0 R, phase-4's operating points, HeraldRescue's premise — paid in measured wrong windows or measured nothing.

**Stage R coverage gain over upstream, p = 1e-3, by readout model** (upstream coverage ~97.6 / 92.4 / 83.5 / 70.7 / 39.3-41.1% at d = 5/7/9/11/15):

| d | `[syn f=0]` (phase 2) | `[syn f=0.6]` (phase 2) | `[cal]` (phases 2C, 3 D5) | `[trace T1=50, FPR=1e-2]` (phase 4b B4) |
|---|---|---|---|---|
| 5 | +0.32 pp | +0.13 pp | +0.15 pp | not run |
| 7 | +1.42 pp | +0.62 pp | +0.79 pp | +0.43 pp (D2) |
| 9 | +3.46 pp | +1.55 pp | not run | not run |
| 11 | +6.10 pp | +2.79 pp | +3.40 pp | +1.88 pp (D2) |
| 15 | +10.67 pp | +4.62 pp | +5.75 pp | +3.11 pp (D2); +4.1-4.4 pp at FPR 3% (B4x) |

- **Why +10.7 pp shrank to ~+3 pp.** The models differ almost entirely in how many *correct* readouts the veto lets through (the false-alarm rate, FPR). Computed from the model, `[syn f=0]` at threshold 0.001 passes 10.4% of correct readouts at p = 1e-3 (5.5% at 5e-4); phase 4's boxcar point sat at 6.7% FPR, its D2/D3K8 points at 29%/49%. Phase 4b's B4x sweep shows one curve through all of them at d = 15, T1 = 50: FPR 1e-2 -> +3.1 pp (97% true), 3e-2 -> +4.1-4.4 pp (93% true), 0.1 -> +5.6-6.0 pp (84%), 0.3 -> +8.5-8.8 pp (70%). The synthetic model sits slightly above the curve because its DEM-level confidence also "sees" reset and ancilla faults (the merged ~7.5p time-like channel), which real analog readout cannot. **The gain is set by the false-alarm rate, not by the discriminator** (identical for D0, D3K8, D2cK8, D2 at matched FPR).
- **Largest safe gain between FPR 1% and 10%** (the question B4x answers): FPR 3% gives **+4.1 to +4.4 pp with 93% true rescues** `[trace T1=50, B4x, d=15]` and no resolved wrong-window increase at any measured point (at-scale safety was run at FPR 1e-2: 0 new wrong in 20 M at d = 11, 95% bound 1.5e-7 `[trace, B5]`; the 3e-2 point has no 20 M-shot run — mark accordingly).
- **Traffic:** R lifts d = 15, p = 1e-3 bandwidth reduction from 1.6x to 2.0x `[syn f=0]`, ~1.9x `[syn f=0.6]`; at matched FPR 1e-2 the combined discriminator+rescue traffic gain over boxcar-no-rescue is 1.05-1.12x `[trace T1=50]`.
- **Safety record of R:** end-to-end LER never worse at any paired point (worst +2 errors on 127; phase 2 `[syn]`); d = 11: 0 new wrong in 30 M `[syn f=0.6]` (bound 1.0e-7) and 0 in 20 M `[trace FPR=1e-2]` (bound 1.5e-7); d = 7 is the soft spot: +11 new wrong in 5 M `[syn f=0.6]` (~2e-6), and on `[device]`-grade readout (1.2% error) +8 to +24 per 1 M at the phase-4 setting — at FPR <= 0.3% the excess is statistically zero (<= 4 in 4 M) but the gain collapses to +0.3 pp. Wrong windows fall in step with rescues: **no threshold makes a d = 7 rescue safer, only rarer** (phase 4b B6).
- **Stage U** (accept any locally consistent misread explanation, phase 3): +6.0-6.4 pp over R at d = 15 `[syn]`, but only 32-37% of its applied explanations are the true misreads, it exceeds the misread-oracle ceiling (impossible for a real misread fixer), it adds 1,103-1,201 wrong windows per 5.5 M at d = 7, 21 per 30 M at d = 11 (resolved nonzero, ~10x upstream's own count), 3 per 2 M `[cal]` at d = 11, and it is 13.4x worse than continuous MWPM under windowed operation. Rejected by its pre-registered rule.
- **HeraldRescue** (phase 4: act on an explicit "a decay happened" flag): exactly +0.00 pp over R everywhere; the herald's precision for "this readout is misread" is 0.17-0.26 and it mostly fires on late decays already read correctly. Dead end, confirmed twice (phase 4 E2/E3, phase 4b: -0.06 pp and unreachable below FPR 1e-2).
- **Misread-oracle ceiling at d = 15, p = 1e-3** (coverage if an oracle un-flipped up to 3 true misreads per forwarded window, correct class only): 52.0-52.2% against upstream 39.3-39.7% `[syn/DEM, phase 3 D1]`; 48.0-49.1% per discriminator `[trace T1=50, 4b]`. R(0.001) `[syn f=0]` reaches 50.0% (84% of the gap); R `[cal]` 45.3%; R at FPR 1e-2 `[trace]` sits 3.9-9.8 pp below its ceiling; U `[syn f=0]` and phase-4's D3K8 point (50.9% at FPR 49%) *exceed* theirs — the signature of accepting false explanations, since reset/ancilla faults aside, nothing legitimate lives above it.

**One sentence:** about +3-4 pp of d = 15 coverage (and ~1.1x traffic) is buyable safely with one extra pipeline stage and a readout-confidence veto at FPR 1-3%; the next +6-13 pp all come from mechanisms that measurably mis-correct, and the honest ceiling for any misread-based method is ~48-52%.

## Q3. Where Pinball loses fidelity

**Conclusion:** Pinball's own mistakes are a small-d phenomenon that dies out ~d^-8 (greedy space-like/edge mispairings, over half involving a misread), its LER excess over MWPM shrinks from +17% to +5% between d = 3 and 7 at p = 1e-3 — the one big fidelity loss in the whole project is cutting the syndrome stream into windows at all, which costs 3.5x LER even with no predecoder error and 163x if each window is decoded blind.

**LER excess over MWPM-only** (phase 1 exp 3, paired, `[hard Pinball]`): +16-18% at d = 3 (all p); +65% / +24% / +19% at d = 5 for p = 2e-4 / 5e-4 / 1e-3; +11% / +5% at d = 7 for p = 5e-4 / 1e-3 (0 errors in 10 M at 2e-4). Later paired runs agree: +4% at d = 7, p = 1e-3 isolated (phase 3 D4: 1.24e-4 vs 1.19e-4).

**Wrong-window rate, p = 1e-3** (phase 1 census): 3.7e-3 (d = 3) -> 3.8e-4 (d = 5) -> 1.2e-5 (d = 7) -> 5e-7 (d = 9) -> < 1.5e-6 / < 3e-6 at d = 11 / 15 (0 events in 2 M / 1 M); fitted slope d^-8.0, i.e. it falls *faster* than MWPM's own LER (slope ~ -3.9) — no crossover at large d. Later large runs sharpen d = 11 to 6.7e-8 (2 in 30 M, phase 3 D3).

- **Which primitives** (phase 2A census of wrong windows): edge and bulk space-like dominate everywhere (e.g. d = 7, p = 1e-3: edge in 408, bulk in 443, spacetime in 270, time-like in 106 of 492 wrong windows); a misread is involved in **31-48%** of wrong windows at d = 3-5 rising to **60-62%** at d = 7 — it enters by deleting/displacing one flag of a real pattern so the greedy spatial pairing mis-consumes the leftovers.
- **Why not the time-like primitive** (phase 1): 84-99% of its false positives are benign (the clear is correct anyway, by DEM construction); its FP *firings* do grow ~d^3.1, but dangerous coincidences almost always leave residual flags, so the window is forwarded — the forwarding filter, not accuracy of the primitive, is Pinball's protection, and only 8-27% of wrong windows contain any time-like FP.
- **Continuous operation** (phase 3 D4 + phase 5 D7, d = 7, p = 1e-3, W = 5 windows): continuous MWPM 8.7-8.9e-5; Pinball with spliced frame 3.1-3.2e-4 (**3.5x**); Pinball with raw-history fallback 8.9-9.2e-5 (1.02-1.04x, but the fallback ships the full history in ~61% of runs); **MWPM window-by-window with no predecoder: 1.42e-2 (163x)**, open cuts 388x. **The penalty comes from windowing itself, not the predecoder** — the no-predecoder control is 46x worse than Pinball's spliced frame (phase 5 D7; overlapping/buffered windows, the standard fix, were not tested).

**Ranked loss sources** (d = 7, p = 1e-3 where all are measurable): 1. windowing with a spliced frame, +260% LER (design issue, hits any predecoder); 2. greedy space-like/edge mispairing, ~+5-19% LER at d = 5-7 (over half misread-assisted; the bulk gate trims ~30% of it); 3. time-like false positives, a minority share of an already small term; 4. at d >= 9, nothing measurable (< 1e-6/window).

**One sentence:** fix windowing (fallback or overlap) before worrying about any primitive — upstream Pinball's own error contribution is already negligible at the distances that matter.

## Q4. The forwarded fraction: is there a pattern?

**Conclusion:** coverage collapses as exp(-c · d^3.3 · p^2) — the chance that *no two* faults land near each other in the window's ~d^3 spacetime volume — so forwarding is driven by ordinary fault pairs, of which only the ~20% containing a misread are rescuable; the mechanisms aimed at the rest (partial forwarding, local decoding) failed their safety tests.

**Upstream coverage, % (every (d, p) measured; phase 1 census, 0.5-2 M shots, confirmed by phase 2/3/5 reruns within 0.3 pp):**

| d \ p | 1e-4 | 2e-4 | 5e-4 | 1e-3 | 2e-3 |
|---|---|---|---|---|---|
| 3 | 100.0 | 100.0 | 100.0 | 100.0 | — |
| 5 | 99.97 | 99.90 | 99.38 | 97.61 | 91.50 |
| 7 | 99.92 | 99.68 | 97.96 | 92.42 | 74.65 |
| 9 | 99.80 | 99.23 | 95.38 | 83.41 | 51.35 |
| 11 | 99.62 | 98.54 | 91.34 | 70.71 | 27.92 |
| 15 | 98.98 | 96.07 | 78.42 | 39.50 | 3.30 |

(forwarded fraction = 100 - coverage; `[trace]`/`[device]` upstream differs only via the misread rate: 41.1% at d = 15 with D2 `[trace T1=50]`, 51.95% at d = 11 `[device]`.)

- **The law** (fit to the 25 points with d >= 5, coverage < 99.99%): free fit **-ln(coverage) = 80.9 · d^3.32 · p^1.95**, rms residual 3.4% of -ln(cov); forcing the exponents to (3, 2) gives c = 245 with point values 178-304 (x1.15 rms scatter) — drifting upward with d, which is what the free d^3.32 absorbs. So "two faults close together, anywhere in d^3 sites" is the right physics, with a mild extra d-dependence (window boundary effects and the growing pattern alphabet). It **breaks at d = 3** (coverage is exactly 100%: every pattern is resolvable when every ancilla is an edge ancilla) and is a few tenths of a pp off at d = 5.
- **d = 21, p = 1e-3 prediction:** coverage 5.6% (free fit) to 10.3% (fixed d^3 p^2), i.e. bandwidth reduction 1.06-1.12x — **bracketing the paper's published 1.08x** (coverage ~7.4%). The project's d <= 15 data and the paper's d = 21 point are one consistent curve.
- **What forwarded windows contain** (phase 3 D1, fractions of forwarded windows): at d = 15, p = 1e-3: multi-cluster 38.7%, collision 14.5%, other 14.2%, single-pattern+misread 11.0%, data chains 9.0%, misread-multi 12.5%. The mix shifts with d: multi-cluster grows 8.0% -> 15.4% -> 38.7% (d = 9 -> 11 -> 15, p = 1e-3) while every misread class shrinks — exactly why the misread-oracle ceiling falls from 87.7% to 52.2% of windows.
- **Phase 5 structure:** 99.9% of residual flags sit in clusters of <= 4 flags (37% singletons, 60% pairs) at d = 15 — but *separation* fails: only 62.5% of clusters are > 3 hops from the next one, 28% touch the window's time edges. Structural ceiling for decoding every cluster locally: 59.7% of forwarded windows at (k = 4, g = 2), 33.9% at g = 3.
- **Partial forwarding** (ship only the clusters + margin): data falls to **3.0%** of upstream traffic at d = 15 (33x) — and the logical error rate explodes (d = 11, 20 M shots: 3.8e-3 vs MWPM's 3.4e-6), for two measured reasons: keeping Pinball's corrections from a window that did not fully resolve is itself unsafe (the "joint residual" floor: 12,125 extra errors in 20 M even with one ideal decode of everything left), and clusters decoded independently send lone flags to the wrong boundary. **Not usable as specified.**
- **Local exact decoding:** non-strict variants hit the structural ceiling exactly (+36.1 pp at d = 15, g = 2) and are wildly unsafe (b = 8.7e-3/window at d = 11); the strict path-locality test removes the second failure mode but bottoms out on the first at ~3e-6/window — the same size as MWPM's entire error rate at d = 11 and 10x the pre-registered 3e-7 bound. **Pre-registered verdict: WEAK lever** (best "safe" setting, 1.10x, passes vacuously by decoding nothing).
- **Ceilings side by side, d = 15, p = 1e-3:** misread oracle 52.0-52.2% coverage `[syn/DEM]` (48-49% `[trace]`); structural local-decode ceiling 75.6% coverage equivalent (59.7% of forwarded windows, g = 2) but unreachable safely; partial-forward data ratio 3% of traffic but LER-broken. The only ceiling anything approaches safely is the misread oracle, via R.

**One sentence:** the forwarded fraction is ordinary pair-density physics (exp(-c d^3.3 p^2)), the largest share of it is multi-cluster residue that only a real decoder can handle, and of the three mechanisms aimed at it only misread rescue survives its own safety test.

## Q5. The computation Pinball does, and whether it can be optimized

**Conclusion:** the claim "Pinball's computation is already near-minimal" is true for the datapath — 3-gate leaves, ~4 k gates total at d = 21 — but the *system* is not register- or energy-minimal: 5x more flip-flops than live state, a clock that never idles, and a forwarding stream whose transmission energy we estimate at ~20x the predecoder's own low-power draw at d = 21, p = 1e-3.

**Inventory** (from `verilog/pinball.sv`, `verilog/leaf_decode.sv`, `src/predecoders.py`; paper figures from arXiv:2512.09807):

- **Leaf primitive** (`leaf_decode.sv`): 2 syndrome bits in -> 1 AND (the match), 1-2 correction bits out, 2 XORs to clear the consumed flags. Three gates (four for the 2-correction hook variant). That is the entire arithmetic of predecoding.
- **Nine pipeline stages**, one syndrome round traverses all nine, one stage per cycle: stage 1 time-like M (clear matching flags in consecutive rounds — pure AND masks, no leaf cells); stages 2-5 the four bulk space-like trials B(1)-B(4) (the four diagonal pairings must run *sequentially* because each consumes flags the next must not see — this serialization is why there are four stages, not one); stages 6-7 the two spacetime directions ST(1)-ST(2); stage 8 hook H (2 correction bits per leaf); stage 9 edge E (leaf vs. a constant '1' boundary flag), plus a final-round-only second edge pass. Complex detection is an OR-reduction over the S leftover flag bits after stage 9, accumulated across the d+1 rounds into one `blk_complex` bit.
- **Instance counts** (exact, from the generate conditions; S = (d+1)(d-1)/2 ancillas/round):

  | d | S | leaf cells (bulk+ST+hook+edge) | ~2-input gates (comb.) | pipeline reg bits (~15S + 10d^2) | raw-window buffer bits ((d+1)·S) |
  |---|---|---|---|---|---|
  | 7 | 24 | 104 | ~400 | ~850 | 192 |
  | 11 | 60 | 272 | ~1,050 | ~2,100 | 720 |
  | 15 | 112 | 520 | ~2,000 | ~3,900 | 1,792 |
  | 21 | 220 | 1,042 | ~4,000 | ~7,700 | 4,840 |

  (O(d^2), as the paper states; the raw-window buffer is *derived* — this RTL keeps 8 pipelined copies of the current round, 5 of the previous, and ~10 d^2-bit correction arrays, but the d+1 unmodified rounds that must be shipped on a complex flag are buffered outside this module.)
- **Clock/latency** (paper, Secs. IV-E, V-C): latency is 9 cycles/round, constant in d. Low-power mode runs the first d-1 rounds at 12.5 MHz, 0.48 V with body bias (9 cycles = 720 ns inside the 800 ns budget of the 1 us round); the last round switches to high-performance 0.8 V, 100 MHz (90 ns within a 100 ns budget). Published: < 0.05 mm^2 at d = 21 (22 nm FDSOI at 4 K), HP power 0.04-0.56 mW, LP 22.2x lower; 2,668 logical qubits at d = 21 fit a 1.5 W 4 K budget.
- **Where the cost sits.** The paper publishes no logic/buffer/transmission split. Estimated from its constants and our measured coverage **[estimated]**: at d = 21, p = 1e-3 a logical qubit emits 220 Mb/s of syndromes and forwards ~92.6% of windows, i.e. ~204 Mb/s x 2.46 pJ/bit ~ **0.50 mW of transmission** against ~0.025 mW of LP predecoder power — forwarding is ~95% of the combined energy, and the predecoder ~5%. At p = 1e-4 (coverage 95.75%, paper) transmission drops ~23x and the two terms are comparable; this is exactly where the paper's biggest energy savings (up to 37-67x) live.
- **Cost of what this project added** (all measured/analytic): stage R = one more pipeline stage reusing the existing neighbor links plus one threshold comparator per readout (phase 2); discriminators per readout sample (phase 4 E5 / 4b B2): D0 boxcar 1 add; D3K8 CUSUM 1.39 ops, 243 state bits; **D2cK8 ~2x boxcar with one multiplier** (the knee of the quality/cost curve, phase 4b); D2 exact 107 MACs + 2,889 bits (not needed); local decoder (phase 5 D6): mean 2.8 add/compare ops per forwarded window at d = 15, 99th percentile 15 — negligible, but attached to an unsafe mechanism.
- **Candid assessment of "near-minimal, little to optimize".** *Evidence for:* the arithmetic is 3 gates/leaf and ~4 k gates at d = 21 (less logic than a small multiplier); area and power are already noise at system level (< 0.05 mm^2, <= 0.56 mW vs a 1.5 W budget); latency is d-independent; streaming already cut the naive O(d^3) primitive set to O(d^2). *Evidence against (where change could matter):* (1) **pipeline registers**: ~15 S + 10 d^2 flip-flop bits vs ~3 S bits of live state — in LP mode the 720 ns round could absorb all nine combinational stages in 1-2 cycles, cutting register count and clock energy several-fold **[estimated from the RTL, not synthesized]**; (2) **activity-proportional energy**: at p = 1e-3 ~1% of ancilla bits are set per round, so fine-grained clock/data gating attacks most dynamic power **[speculation]**; (3) **the buffer** is small (<= 5 kb) but off-module and untracked **[measured gap]**; (4) **forwarded-data energy dominates** (our 20x estimate above), so the levers that matter are the ones this project measured: stage R (traffic 1.6x -> 2.0x `[syn f=0]`, ~1.9x `[syn f=0.6]`) and a better in-fridge discriminator (D2cK8 at ~2x boxcar cost) — while partial forwarding (33x data saving, LER-broken) and local decoding (WEAK) do not survive **[measured]**.

**One sentence:** stop optimizing the AND gates — the predecoder's energy story is decided by its registers, its idle activity, and above all by every window it forwards.

---

## Numbers safe to quote

1. Upstream Pinball coverage at d = 15, p = 1e-3: **39.3-39.7%** (isolated d+1-round windows, SI1000 noise; phases 1-4b agree).
2. Coverage law: **-ln(coverage) = 80.9 · d^3.32 · p^1.95** (fit over d = 5-15, p = 1e-4-2e-3, rms 3.4% in ln-ln; fixed-form c·d^3p^2 gives c ~ 245 +- 15%).
3. Predicted d = 21, p = 1e-3 bandwidth reduction **1.06-1.12x**, matching the paper's 1.08x.
4. Pinball wrong-window rate at p = 1e-3: **3.7e-3 (d=3) -> 1.2e-5 (d=7) -> 6.7e-8 (d=11)** (phase 1 census; phase 3 D3 30 M shots).
5. Pinball LER excess over MWPM-only at p = 1e-3: **+17% (d=3), +19% (d=5), +5% (d=7)** [syn-free, hard Pinball, paired].
6. Misreads are involved in **31-62%** of Pinball's wrong windows (growing with d), via the space-like/edge primitives (phase 2A).
7. Bulk space-like confidence gate: **-30% wrong windows at d = 5-7 for ~0.1 pp coverage** `[syn f=0]`, -13% at f_hard = 0.6; backfires at d = 3.
8. Stage R at d = 15, p = 1e-3: **+10.7 pp `[syn f=0]` / +4.6 pp `[syn f=0.6]` / +5.8 pp `[cal]` / +3.1 pp `[trace T1=50, FPR=1e-2]` / +4.1-4.4 pp at FPR 3e-2 (93% true)**.
9. R safety: **0 new wrong windows in 30 M `[syn f=0.6]` and in 20 M `[trace T1=50, FPR=1e-2]` at d = 11** (bounds 1.0-1.5e-7); +11 in 5 M at d = 7 `[syn f=0.6]`; +8-24/M at d = 7 `[device]` at phase-4 settings.
10. Misread-oracle coverage ceiling at d = 15, p = 1e-3: **52.0-52.2%** `[syn/DEM]`, 48.0-49.1% `[trace T1=50]`.
11. Stage U: **+6 pp over R but 21 new wrong windows in 30 M at d = 11** `[syn f=0.6]` and >1,000 per 5 M at d = 7 — rejected.
12. Windowing: spliced-frame windowed decoding costs **3.5x LER even for upstream Pinball, and 163x for MWPM-with-no-predecoder** (d = 7, p = 1e-3, W = 5; phase 5 D7) — the penalty is the windowing, not the predecoder.
13. Residual flags at d = 15: **99.9% in clusters of <= 4 flags**; partial forwarding ships **3% of the data and breaks LER by orders of magnitude**; local decoding verdict **WEAK** (safe floor ~3e-6/window from Pinball's own kept corrections).
14. Discriminator upgrade (boxcar -> Bayesian D2): misread rate **0.50% -> 0.45%** and MWPM LER **-8%** at T1 = 50 us (**-34%** at T1 = 20 us) `[trace]`; D2cK8 achieves it at **~2x boxcar hardware**.
15. Pinball hardware: **~1,042 three-gate leaf cells, ~4 k gates, ~7.7 kb pipeline registers at d = 21**; < 0.05 mm^2, <= 0.56 mW HP / 22x lower LP (paper); estimated forwarding transmission at d = 21, p = 1e-3: **~0.5 mW/logical qubit, ~20x the LP predecoder power** [estimated].

## Claims withdrawn or superseded

- **Phase 4 (superseded by 4b):** "D3 (CUSUM) is the best discriminator" — artifact of comparing at false-alarm rates of 7% (D0) vs 49% (D3K8); at matched FPR all discriminators are nearly equal for rescue, and D2 is strictly best at hard decisions. "Trace-aware readout triples stage R's gain" (+11.6 vs +5.1 pp) — same artifact; at matched FPR the gain is discriminator-independent. "Boxcar-cost hardware suffices" — by the pre-registered rule D3K8 falls 0.92 pp short; the knee is D2cK8 at ~2x boxcar. Phase 4's absolute coverages carried an "UNVALIDATED PIPELINE" flag (library bias, z = -3.5 at d = 11); phase 4b's recalibrated pipeline passes (z = -0.1) and its numbers replace them.
- **Phase 4's oracle-beating +11.6 pp at d = 15** reproduces only at a 49% false-alarm rate with 37% false rescues; retired as an operating point.
- **HeraldRescue** (phase 4): no measurable benefit over R anywhere; retired.
- **Phase 2's "LER unchanged at d <= 7"** for R: holds only at phase-2 sample sizes; phase 3's 5 M-shot run resolves +11 wrong windows at d = 7 `[syn f=0.6]` (~2e-6/window).
- **Phase 3's hypothesis that the `other` cluster class was mostly edge-consumed flags**: wrong (15.7% non-R-shape vs 7.5% edge-consumed).
- **Phase 5 pre-registration misses**: flags are *more* concentrated in tiny clusters than predicted (99.9% vs 85%); partial forwarding's outcome change was under-predicted by 10x; local decoding's wrong windows by 90x; open-cut windowed decoding is the worst arm, not a mild variant. The pre-registered local-decode selection rule was too lenient (a sign test passed a setting that 20 M shots later showed 176 wrong windows).
- **Every phase-1-3 confidence number is an upper bound**: the synthetic model's effective FPR is ~10% and its DEM-level confidence sees reset/ancilla faults that physical readout cannot (phases 1, 2 and 3 said so; phase 4b quantified it).

## Open questions, ranked by how much they would change the conclusions

1. **The real SNR-vs-decay split of readout error (f_hard / T1) on target hardware.** Every soft-information gain in this project moves by 2-3x across the plausible range; it is a measurement, not a simulation, away (phases 2C, 3 D5, 4b).
2. **Overlapping or buffered windows** for continuous operation. The 3.5x windowing penalty (and the raw-fallback's 61% full-history shipping) dominates every fidelity number in deployment; the standard fix was never tested here (phase 5 D7 limitation).
3. **Safety of R at FPR 3e-2 at scale** (20 M+ shots at d = 11, and device-grade d = 9): would confirm or kill the +4.4 pp operating point that currently rests on 300 k-shot zeros.
4. **Why Pinball's kept corrections set a ~3e-6 floor** — a variant that discards its corrections for *partially* resolved windows (rather than all-or-nothing) was never tried and would reopen the local-decoding question (phase 5 Q3, cause 1).
5. **Hardware-validated energy split** (logic vs buffer vs transmission): our 95%-transmission estimate at d = 21, p = 1e-3 is arithmetic on paper constants, not a measurement; it decides whether traffic reduction or logic optimization matters at all (Q5).
6. **d^3.32 vs d^3**: a d = 17-21 coverage run would pin the law's exponent and sharpen every extrapolation (Q4; cheap).
