# Phase 5 brief: can Pinball's leftovers be decoded locally?

**Setup.** Pinball is a fast predecoder. If it clears every flag (a detector that fired) in a window, it keeps its answer; if any flag is left, it forwards the whole window to the full decoder (MWPM). This phase asked whether the leftover flags could be handled more cheaply. All seven experiments ran in full.

**Verdict: weak lever.** The leftovers are small and cheap to decode, but no setting that decodes anything stayed within the safety bound.

**How leftover flags are grouped** (cluster = leftover flags within 2 steps of each other in the decoder's graph; p = 1e-3):

| d | windows forwarded | leftover flags per forwarded window | lone flags | in pairs | in clusters of 3-4 | larger |
|---|---|---|---|---|---|---|
| 7 | 7.6% | 1.6 | 49% | 49% | 1.2% | 0% |
| 11 | 29% | 2.0 | 41% | 57% | 2.2% | <0.1% |
| 15 | 60% | 2.8 | 37% | 60% | 2.7% | 0.1% |

Size is not the problem; position is. At d = 15, 28% of clusters are in the first or last two rounds of the window, and 31% of forwarded windows have two clusters within 3 steps of each other.

**Partial forwarding** (send only the leftover clusters; keep Pinball's corrections). At d = 15 it sends 3% of the data, 33 times less. It does change outcomes: 5.6% of forwarded windows get a different logical answer, and at d = 11 the logical error rate rises from 3.4e-6 to 1.8e-2 (20 million windows). Not usable as specified.

**Local decoding** (if every leftover cluster is small and isolated, decode each alone and keep the window). On paper, coverage at d = 15 rises from 40% to 76%. Safety at d = 11, 20 million windows:
- Plain version: 174,661 new errors. The full decoder makes 67 in total.
- With a "strict" test (the cluster's fix must stay close to the cluster): 100 to 500 times fewer. The best setting had 60 new errors (3e-6 per window) for 7 points of coverage.
- The bound was 3e-7, which allows at most 1. Only settings that decode nothing at d = 11 meet it.

**Why it fails.** Two measured causes. (1) A lone flag decoded alone is sent to the patch boundary, when the full decoder would pair it with a partner a few steps away; the strict test fixes most of this. (2) When Pinball leaves flags behind, some pairings it already made are wrong: even an ideal decoder working on the leftovers makes 12,125 errors in 20 million windows. Upstream avoids this by discarding its work whenever anything is left.

**Cost per window.** Negligible: 2.8 arithmetic operations on average at d = 15 (99th percentile 15). Cost is not the obstacle.

**Seam control.** Phase 3 found chained windows about 3.6x worse than one continuous decode. The missing control, the full decoder run window by window with no predecoder, is **163x worse** (d = 7, 5 windows, 2 million runs); Pinball in the same setup is 3.5x worse. The penalty comes from cutting the history into windows that cannot see each other, not from the predecoder. Overlapping windows were not tested.

**What this means.** A predecoder can be more aggressive safely only if it can show its local answer is the one the full decoder would give, and "small and far from other leftovers" does not show that. The leftovers are the wrong thing to decode, because Pinball's earlier pairings in the same window are already suspect; a correct scheme would have to decode the original flags around each leftover cluster. Until then, the safe ways to cut traffic are the earlier ones: fixing misreads (stage R) and fixing the window seams.

*Details: RESULTS.md, "Phase 5". Predictions written beforehand: docs/phase5_predictions.md; 6 of 12 missed, mostly by underestimating how often local decoding goes wrong.*
