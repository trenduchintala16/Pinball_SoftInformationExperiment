# Phase 12 brief: does a cluster-growing (union-find) decoder clear the accuracy bar?

**Bottom line.** Yes, if the links of the decoding graph have weights. At distance 11 and error rate 1e-3, a
union-find decoder in which all odd clusters grow at once, link weights are rounded to 3 bits and an exact
matcher works inside each cluster makes **1.09 times** the logical errors of full matching [1.06, 1.12]:
1,510 against 1,389 on the same 458 M blocks. Without any matcher (plain peeling, 4-bit weights): 1.29
[1.24, 1.35]. By the rule fixed before the run:

- **Union-find clears the bar at p = 1e-3** (d = 11; at most 2.0 with the interval below 3.0).
- **Union-find clears the bar at p = 7e-4** (d = 11: 308 errors against 261, 1.18 [1.12, 1.25]).
- From d = 11 to d = 13 the ratio is **level**: 1.09 to 1.12, a factor 1.03 [0.96, 1.11]. Promatch went from
  4.5 to 12.7 (factor 2.8) and its baseline from 13.1 to 49.0 (phase 11, different blocks).

The simplest pulse design, all links equally long with peeling, does **not** get there: 4.76 times MWPM
[4.52, 5.01] at d = 11, growing with distance. The weights are what makes union-find work on this noise.

**How many things were compared.** 35 union-find variants ran on every block (3 growth orders x 5 link-length
sets x 2 corrections, plus 5 with a capped matcher). The verdict uses one, picked by a rule written before the
run from a pool of 8: fewest errors at the main point, on the same blocks it is scored on. The winner is 9
errors ahead of the runner-up (4 bits, 1,519), so "3 bits rather than 4" is not a finding. All four matching
variants of the pool and 3- and 4-bit peeling clear the bar, so the verdict does not hang on the pick.

**Limits.** Simulation only, SI1000 noise, one check type, blocks of d rounds sampled from the error model.
No hardware or timing model: Part B describes the decoder model, not a circuit.

Terms. *Flag* = a check that changed between rounds. *Block* = one memory experiment of d rounds. *MWPM* =
full matching (PyMatching) on the block. *Cluster* = a connected group of vertices that starts as one flag;
*odd* = it holds an odd number of flags and has not reached the boundary; only odd clusters grow. *Link* = an
edge of the decoding graph. *Peeling* = the standard union-find correction: a tree through each cluster,
pruned from the leaves. *Matching inside clusters* = PyMatching on each cluster's flags alone. *Ratio* =
logical errors divided by MWPM's on the same blocks; brackets are 95% paired intervals. *Pairings* of k flags
= ways to pair them up; 14 flags give 135,135, the phase 11 matcher's budget. *Operational* = MWPM made fewer
than 200 errors, so no ratio is given.

**Reference implementation: fusion-blossom 0.2.13** in its union-find mode (`max_tree_size=0`). The installed
`ldpc` 2.4.1 does have a `UnionFindDecoder`, but its peeling mode hangs on some of our blocks and its other
mode is 12 to 36 times worse than MWPM, so it is not used for any conclusion. **Our decoder** is C++, written
as a mesh would run it: each vertex and link holds a few bits, growth is in synchronous unit steps, nothing is
sorted; a slow literal step-by-step model gives the same clusters and step counts on every block tried.

**Gates: all four pass, one only by its wording.**
G1: MWPM at d = 11 makes 3.03e-6 errors per block against 3.09e-6 in phase 11 (0.44 standard errors apart).
G2: 0 invalid corrections in 112 M to 812 M blocks per point, at every distance.
G3: the named variant (smallest cluster first, full precision, peeling) agrees with the reference on 99.985%
to 99.9993% of blocks, above the 99.5% line. That line cannot fail at these error rates, and the error rates
do not agree (6,279 against 3,756 at d = 7). The cause is the growth order: fusion-blossom grows all clusters
at once, and our all-at-once variant differs from it on 13 blocks of 79 M (3,755 / 718 / 87 errors against
3,756 / 720 / 87 at d = 7 / 9 / 11).
G4: every variant's error rate falls from d = 7 to 9 to 11 (pulse-friendly: 1.2e-4, 2.0e-5, 3.3e-6).

**Accuracy (Part A).** Errors; ratio to MWPM. "At once" = all odd clusters grow in every step.

| decoder | d = 9, p = 1e-3 | d = 11, p = 1e-3 | d = 13, p = 1e-3 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| blocks; MWPM errors | 154 M; 2,943 | 458 M; 1,389 | 518 M; 232 | 812 M; 261 |
| at once, equal lengths, peeling | 10,523; 3.58 | 6,609; 4.76 [4.52, 5.01] | 1,448; 6.24 | 1,242; 4.76 |
| at once, 2-bit weights, peeling | 6,692; 2.27 | 3,847; 2.77 [2.64, 2.91] | 790; 3.41 | 655; 2.51 |
| at once, 3-bit weights, peeling | 4,020; 1.37 | 1,990; 1.43 [1.37, 1.49] | 346; 1.49 | 394; 1.51 |
| at once, 4-bit weights, peeling | 3,689; 1.25 | 1,797; 1.29 [1.24, 1.35] | 317; 1.37 [1.25, 1.50] | 349; 1.34 [1.23, 1.46] |
| at once, full precision, peeling (reference) | 3,548; 1.21 | 1,706; 1.23 [1.19, 1.27] | 303; 1.31 | 323; 1.24 |
| at once, equal lengths, matching in clusters | 3,149; 1.07 | 1,546; 1.11 [1.08, 1.14] | 282; 1.22 | 286; 1.10 |
| **at once, 3 bits, matching in clusters (verdict)** | 3,144; 1.07 [1.05, 1.08] | **1,510; 1.09 [1.06, 1.12]** | 261; 1.12 [1.05, 1.21] | 308; 1.18 [1.12, 1.25] |
| at once, 4 bits, matching in clusters | 3,176; 1.08 | 1,519; 1.09 [1.07, 1.12] | 270; 1.16 | 301; 1.15 |
| at once, 3 bits, matcher capped at 14 flags (added) | 3,187; 1.08 | 1,613; 1.16 [1.13, 1.20] | 304; 1.31 [1.20, 1.43] | 317; 1.21 |
| smallest first, one at a time, full, peeling (reference) | 6,671; 2.27 | 3,800; 2.74 [2.60, 2.87] | 764; 3.29 | 789; 3.02 |
| smallest first, ties together, full, peeling (added) | 3,511; 1.19 | 1,673; 1.20 [1.16, 1.25] | 296; 1.28 | 322; 1.23 |
| Promatch baseline (phase 11, **different blocks**) | 3.62 | 13.1 [12.3, 13.9] | 49.0 [45.0, 54.0] | 11.3 |
| Promatch full combination (phase 11, **different blocks**) | 1.49 | 4.54 [4.29, 4.80] | 12.7 [11.7, 13.9] | 3.01 |

Verdict decoder at d = 11, p = 1e-3: wrong where MWPM is right on 216 blocks, right where MWPM is wrong on 95
(p = 7e-4: 54 and 7). Ratio from d = 9 to 11 to 13: 1.07, 1.09, 1.12 (4-bit peeling 1.25, 1.29, 1.37; equal
lengths with peeling 3.58, 4.76, 6.24; Promatch full combination 1.49, 4.54, 12.7).
d = 15, p = 1e-3 is operational (141.5 M blocks, MWPM 8 errors; started late, 30 minutes): raw errors 12 for
the verdict decoder, 17 for 4-bit peeling, 76 for equal lengths with peeling. No ratio, no statement.

**What a pulse design would have to do (Part B)**, 3-bit weights, all clusters at once. A link is 8 to 14
steps long. Cells: mean / 99.99th percentile / largest.

| | d = 9 | d = 11 | d = 13 | d = 11, equal lengths |
|---|---|---|---|---|
| B1 growth steps | 7.0 / 22 / 38 | 7.6 / 22 / 42 | 8.1 / 24 / 48 | 1.7 / 4 / 10 half links |
| B2 clusters per block | 5.6 / 15 / 21 | 10.2 / 22 / 30 | 16.7 / 32 / 42 | 9.3 / 20 / 28 |
| B2 flags per cluster | 2.0 / 10 / 26 | 2.0 / 10 / 30 | 2.1 / 10 / 40 | 2.2 / 14 / 41 |
| B2 cluster diameter in links | 1.3 / 8 / 19 | 1.2 / 9 / 21 | 1.2 / 9 / 23 | 1.4 / 10 / 23 |
| B3 pairings per block: median / 99th / 99.99th percentile | 6 / 24 / 10,403 | 11 / 114 / 135,145 | 19 / 127 / 135,260 | 12 / 954 / 34 M |
| B3 blocks above the phase 11 budget of 135,135 | 0.007% | 0.017% | 0.035% | 0.11% |
| B4 state bits, growth / with peeling (model count, not a circuit) | 8,980 / 12,925 | 16,684 / 23,915 | 27,868 / 39,833 | 9,422 / 16,653 |
| B5 blocks where three clusters meet at one vertex in one step | 21% | 36% | 53% | 73% |
| B5 blocks where two fronts reach the same empty vertex in one step | 4.3% | 7.7% | 12% | 15% |

B3: the typical block needs about 11 pairings against 135,135 for every block in phase 11, but the largest
cluster seen had 30 flags (6e15 pairings), so the mean is meaningless and an exhaustive matcher needs a
fallback; the capped row above is that fallback. B4: 3 bits per vertex and a 4-bit counter per link for
growth (2 bits with equal lengths), 5 and 1 more for peeling, 3 more per link if lengths are stored; the phase
11 design held 65,520 to 268,856 bits. B5: fronts meeting inside a link (10.7 per block) need no arbiter;
meetings on a vertex are common, not a corner case, and finer weights make them rarer (4 bits: 30%).

**Unexpected.** (1) I predicted about 3 times MWPM and "marginal"; it is 1.1 to 1.4 and level with distance.
(2) Equal lengths cost 3.7 times the errors of 4-bit weights, and 2 bits are not enough: SI1000 weights span
4.15 to 8.23. (3) The matcher rescues even equal lengths (1.11), but not when capped at 14 flags (2.26, and
4.24 at d = 13). (4) Strict smallest-first growth, which I had written down as the original algorithm, is far
worse than growing everything at once (2.74 against 1.23); serving ties together removes the difference.
(5) Three-way meetings happen in a third or more of all blocks. (6) ldpc's decoder hangs. Predictions written first: 21 of 45 right; the misses were
mostly my being too pessimistic about weighted union-find.

**Deviations.** (1) The branch did not exist and was created; old untracked logs were present. (2) Reference
is fusion-blossom, installed with `--no-deps`; nothing else was installed. (3) G3 passes by wording only (see
above); the smallest-first variant has no independent check beyond the literal model. (4) Added after the
first test, outside the pre-registered pool: the "ties together" order and the capped matcher. (5) The
verdict decoder was chosen on the blocks it is scored on. (6) "Full precision" is 16-bit integers. (7) For
matching inside clusters, clusters of one or two flags are answered from tables PyMatching filled (identical
on 24,000 blocks x 12 settings); the matcher uses unrounded weights. (8) A cluster with several boundary links
is peeled toward the nearest one. (9) "Level" means the interval of the factor contains 1; up to 11% growth
per step is not excluded. (10) Pairings are given as percentiles, B4 is a count from the model. (11) A watcher
script of mine failed, the machine idled for 80 minutes, and d = 15 was cut to 30 minutes. (12) `.gitignore`
was left alone; the figure palette checker could not be run (no node). 46 processes, 151 core-hours, about 5.3 of 6 hours.

**Not verified:** hardware of any kind, timing in nanoseconds, the cost of an exact matcher on the rare large
clusters, the smallest-first order against an independent decoder, ldpc's internal rule (source not shipped),
real readout data, other noise models, the other check type.

Full numbers: `RESULTS.md` (Phase 12), `artifacts/phase12/results.json`, `tables.md` (all 35 variants),
`score.md`, two figures in `artifacts/phase12/plots/`. Rerun: `./run_phase12.sh`.
