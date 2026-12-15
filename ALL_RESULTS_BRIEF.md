# Pinball project, phases 1-5, in one page

Pinball is a tiny cold-chip filter for quantum error correction: it looks at each *window* of error-check bits, fixes the easy cases itself ("coverage"), and forwards the hard ones to the big decoder at room temperature. We asked five questions about it across five simulation campaigns (full detail and labels: ALL_RESULTS_SUMMARY.md).

**1. Can readout confidence stop Pinball from making mistakes? A little, where it doesn't matter.**
Gating Pinball's riskiest pattern-matchers on "how trustworthy was this measurement" removes up to 30% of its wrong answers at small code sizes for ~0.1 points of coverage — but Pinball's wrong answers die out on their own as the code grows (below 1 per 10 million windows by d = 11), so the gates fix a non-problem and even backfire at d = 3. The stronger conservative move is a better readout discriminator with no gate at all: it cuts the raw decoder's logical error rate 8-34%.
*Key number: Pinball's end-to-end accuracy cost shrinks from +17% (d = 3) to +5% (d = 7) and its own wrong windows fall ~d^-8.*

**2. Can confidence let Pinball act more often? Yes — worth about +3 to +4 points of coverage, honestly.**
One extra pipeline stage ("rescue": re-explain a forwarded window as a known pattern plus one misread measurement, if that readout looks suspicious) gains +3.1 to +4.4 points of coverage at d = 15 at a 1-3% false-alarm rate, with 93-97% of rescues provably right and zero new wrong windows in 20-30 million trials at d = 11. Early claims of +10.7 points came from models that effectively flagged 10-49% of perfectly good readouts; every scheme that gained more than ~4 points (stage U, no-confidence rescue) was caught creating wrong answers.
*Key number: +4.4 points of coverage at d = 15 is the largest gain with >= 90% true rescues.*

**3. Where does Pinball actually lose fidelity? In windowing, not in its logic.**
Cutting the measurement stream into windows costs 3.5x in logical error rate even when Pinball makes no mistake at all — and 163x if each window is decoded blind with no predecoder. Pinball's own mispairings are a distant second and vanish with code size.
*Key number: windowed-no-predecoder is 163x worse than continuous decoding; Pinball spliced is 3.5x.*

**4. Is there a pattern in what gets forwarded? Yes — simple pair-collision physics.**
Coverage follows exp(-c · d^3.3 · p^2): forwarding happens when two independent faults land near each other anywhere in the window's volume. The law predicts the paper's own d = 21 bandwidth figure (we get 1.06-1.12x; the paper reports 1.08x). Most forwarded windows hold several small flag clusters; only the ~20% containing a misread are safely rescuable. Shipping just the clusters (3% of the data) or decoding them locally both failed safety tests badly.
*Key number: the misread-rescue ceiling is ~52% coverage at d = 15 vs 39% upstream; nothing above it is honest.*

**5. Is Pinball's computation worth optimizing? The logic, no; the system, yes.**
The entire datapath is ~1,000 three-gate cells (~4,000 gates, < 0.05 mm^2, under 0.56 mW) at d = 21 — near-minimal. But it carries ~5x more pipeline registers than live state, clocks regardless of activity, and above all, forwarding windows costs an estimated ~0.5 mW per logical qubit at d = 21 (worst case) — roughly 20x the predecoder's own low-power draw. The best readout discriminator worth building costs ~2x a boxcar filter.
*Key number: ~95% of the predecoder-plus-transmission energy at d = 21, p = 1e-3 is the forwarding, ~5% is Pinball.*

**Bottom line.** Pinball's accuracy was never the problem and its logic was never the cost. The leverage, in order: fix windowed operation (overlap/fallback), reduce what gets forwarded (rescue stage: traffic 1.6x -> ~1.9-2.0x at d = 15), and read the qubits out better in the first place (~2x-boxcar Bayesian discriminator). The decisive unmeasured quantity for all soft-information gains is the real device's split between noisy and silently-wrong readouts.
