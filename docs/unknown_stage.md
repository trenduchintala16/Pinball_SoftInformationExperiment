# Stage U: unknown-assignment predecoding (written before implementation)

Stage U generalizes stage R ([rescue_patterns.md](rescue_patterns.md)).
Stage R matches five fixed two-flag "primitive plus one misread" shapes.
Stage U treats every borderline ancilla readout as **unknown**, like an
erasure, and searches for a small set of those readouts which, if they
were misread, would make the whole residual window explainable by the
ordinary Pinball primitives. R1-R5 are the special cases with one or two
unknowns and one primitive.

Notation is as in `rescue_patterns.md`: `a(r)` is detector site
(syndrome index `a`, detector round `r`), and a window has detector rounds
`0..R-1` (`R = d+1` for a standard window). Confidence-of-misread
`conf[t, a]` is defined for measurement rounds `t = 0..T-1` (`T = d`
for a standard window).

## 1. The patterns (the decomposition alphabet)

The pattern tables are built in `src/predecoders_unknown.py:PatternTables`
from the same index arithmetic as the upstream primitives, and a test
checks each one against upstream.

| P | flags | correction | table source |
|---|---|---|---|
| P1 bulk space-like | {x(r), y(r)}, x and y diagonal neighbours | shared data qubit | `_clear_bulk_data_errors` |
| P2 edge | {a(r)}, `a` an edge ancilla (odd row col 0, even row last col) | fixed boundary qubit | `_clear_edge_data_errors` |
| P3 spacetime | {upper(r-1), lower(r)} | shared data qubit | `_clear_spacetime_errors` |
| P4 hook | {c(r-1), a(r)}, c two rows above a, same column | two data qubits | `_clear_hook_errors` |
| P5 time-like | {a(r-1), a(r)} | none | `_clear_measurement_errors` |

A flag set `F` **decomposes** if it can be partitioned into disjoint
instances of P1-P5. The empty set decomposes trivially. The search
enumerates every partition, but it only needs to keep the distinct
*logical classes* (see section 4), so it stops early once both classes
have been seen.

## 2. Unknowns and candidates

- A measurement `(a, t)` is UNKNOWN when `conf[t, a] > u_threshold`.
  Confidences lie in (0, 0.5], so `u_threshold >= 0.5` makes nothing
  unknown.
- Flipping (un-misreading) `(a, t)` toggles detectors `a(t)` and
  `a(t+1)`.
- **Candidate set.** An UNKNOWN measurement is a candidate only if it is
  near a residual flag `b(r)`, meaning both:
  - *lattice locality*: graph distance between ancillas `a` and `b` is
    at most `locality` (default 2). The graph is the X-ancilla graph
    whose edges join ancillas sharing a data qubit, i.e. P1's diagonal
    links. A hook partner is 2 steps away.
  - *time locality*: one of the two detectors the measurement toggles is
    within 1 round of the flag, `min(|t - r|, |t+1 - r|) <= 1`, which is
    `r-2 <= t <= r+1`.
- Measurements whose second detector would fall outside the window are
  never candidates. In continuous operation this means the last
  measurement of a non-final window is excluded, so a hypothesis never
  touches a neighbouring window's syndrome.
- **Residual-weight cap.** A window whose residual (after upstream and,
  if enabled, stage R) has more than 8 flags is forwarded without
  searching. Two reasons: (i) the bitmask search below is written for a
  bounded flag count, and a hardware unit needs a fixed bound; (ii) a
  residual that large is far beyond "a few misreads broke a few
  patterns", and resolving it locally is exactly what a predecoder
  should not attempt. The census (experiment D1) measures how many
  forwarded windows the cap excludes.

## 3. The search

Find subsets `S` of candidates with `|S| <= k_max` such that the residual,
with every member of `S` toggled, decomposes. Enumerate `S` by
increasing size and stop at the first size `m` that has any solution.
All solutions of size `m` are collected, which means every size-`m`
subset is examined.

**Exact pruning (implementation detail; it does not change results).** Call a
residual flag *bad* if it is not on an edge ancilla and has no P-partner
among the residual flags. After upstream Pinball every residual flag is
bad (see section 6). A bad flag can only be fixed if `S` toggles that flag
or toggles one of its P-partner positions. So `S` is a solution only if
the union of its members' "reach" covers every bad flag. This is a
bitmask OR test that is necessary but not sufficient, and only subsets
that pass it are given to the full decomposition check. The reported
**search cost** is the brute-force count a hardware enumerator would
examine:

    cost = sum_{s=0}^{min(m, k_max)} C(n, s)     (m = minimal solution size,
                                                 or k_max if none)

where `n` is the number of candidates. The pruned count (subsets that
reached the decomposition check) is reported alongside it.

## 4. Decision rule

"Same data correction" means equal **up to stabilizers**. Take two
explanations of the same residual: (toggle set S1, decomposition D1) and
(S2, D2). Together they form a closed cycle in the window's spacetime
decoding graph. Its time-like edges carry no data correction, and the
window has no time-like boundary (round 0 is referenced to the prepared
state and the last round to the data readout). So the two data
corrections differ by a product of stabilizers or by a logical operator,
and the observable parity of the correction tells which. Each solution is
therefore labelled with its **logical class**, the parity of its
correction on the X-observable support (left column of data qubits). The
decoder can compute this itself, because it knows the code. Then:

- If every minimal solution falls in one class, apply the one with the
  largest product of confidences (ties broken by enumeration order:
  candidates sorted by `(t, a)`, combinations in lexicographic order,
  the first decomposition found), clear the window, and XOR its
  correction into the batch corrections. The choice cannot change the
  logical outcome, because all choices are in the same class. It only
  makes the applied `S` the likeliest true misread set, which matters
  for the ground-truth audit. The first implementation applied the
  first-found solution, and smoke runs showed it often audited as
  "false" when the other R1-style hypothesis was the true one.
- If minimal solutions disagree on the class:
  - `tiebreak="none"`: forward the window (counted as *ambiguous*).
  - `tiebreak="confidence"`: pick the minimal `S` with the largest
    product of confidences-of-misread. If that `S` is itself ambiguous
    (two decompositions in different classes), forward.

`u_threshold = 1.0` leaves no candidates, so only `S = ∅` is tried. By
section 6 that never decomposes, so the output is bit-for-bit upstream
(or R-only when `use_R`). pytest checks this on sampled windows without
any special-case shortcut in the code.

## 5. Interaction with stage R

`PinballUnknown(..., use_R=True)` runs stage R at its own threshold
(`rescue_threshold`, default 0.001, the phase-2 safe point and the D3
comparator) and then runs stage U on what R leaves. The two thresholds are kept
separate so that R's residual does not depend on `u_threshold`. That lets
the D2 sweep share one search across all `u` values (section 7). With
`use_R=False`, stage U subsumes R's shapes, and R1, R2, R4 and R5 are
`|S| = 1` solutions. R3 `{a(t), a(t+2)}` is also an `|S| = 1` solution,
which was found while testing: un-flipping either `a@t` or `a@t+1`
leaves a P5 pair, and P5 (a time-like pair, i.e. a misread) is in the
alphabet whether or not that readout looked borderline. So for R3,
stage U's confidence veto is an OR, where stage R's is an AND. Both apply
no correction, so a wrong R3 explanation cannot move the logical class.
More generally, P5 in the alphabet lets U explain residuals with
*confident* misreads as long as one unknown readout unlocks them. This is
intended, because f_hard misreads look confident. U also resolves
windows that contain several such pairs at once, and pairs whose partner
flag R would need was consumed elsewhere.

## 6. Why the empty hypothesis never fires after upstream

Upstream processes each round pair `(r-1, r)` with every primitive and
never touches round `r-1` again. Any P1, P3, P4 or P5 pair still active
in the residual would have been active when its primitive ran on that
round pair (primitives only clear bits), so it would have fired. Edge
flags are cleared from every round, including the final one. So the
upstream residual has no P-pairs and no edge flags, and `S = ∅` cannot
decompose it. Stage R only removes flags, so the same holds after R.
This is also checked empirically: the census and the sweep count
`size-0 solutions`, which should be zero.

## 7. Implementation for sweeps

`PatternTables.search(residual, conf, u_min, k_enum)` enumerates the full
search at the loosest threshold and returns every solution with
`|S| <= k_enum`, without stopping early, each tagged with its size, the
minimum confidence over its members, the product of their confidences,
its logical class(es) and a representative correction.
`decide(result, u, k_max, tiebreak)` then keeps the solutions admissible
at `u` (min conf > u, size <= k_max) and applies section 4. Because the
candidate sets are nested in `u`, this gives exactly what a fresh search
at `(u, k_max)` would give. pytest checks this against
`PinballUnknown.decode_batch` for every grid point.

## 8. Hardware interpretation

- **Unknown marking**: one |z| comparator per readout, the same cost as
  the phase-1 gate and the phase-2 rescue veto (`conf > u` is
  `|z| < ln(1/u - 1) / (2 mu)`).
- **Candidate collection**: unknown flags in a fixed local spacetime
  neighbourhood of each residual flag (≤ 13 ancillas x 4 measurement
  rounds per flag at locality 2). This is a fixed-fan-in OR tree.
- **Search**: a bounded enumerator over at most `C(n, ≤k_max)` subsets.
  Each step is a toggle followed by a decomposition check over ≤ 8 + 2k
  flags. The decomposition check is the existing primitive logic run
  speculatively on a scratch copy. The experiments report the
  distribution of `n` and of the brute-force cost, so the latency and
  area argument can rest on measured worst cases rather than averages.
  Stage U is the first stage here that is not a single fixed-latency
  pass. Its worst-case latency is set by the cap (`n`, `k_max`), and that is
  the hardware price of the extra coverage.
- **Off-chip**: nothing new. A resolved window sends no syndrome; an
  ambiguous or capped window is forwarded exactly as before.

## 9. Known limitations

- The confidence model is the synthetic Gaussian of
  `src/soft_readout.py`. Every stage-U number depends on it and is
  labelled with `f_hard`. f_hard = 0 is optimistic.
- The decomposition alphabet is only P1-P5. Residuals whose lowest-order
  explanation is a data chain (no misread) cannot be resolved by any
  `S`. The census (D1) measures that share, and the oracle ceiling bounds
  stage U from above.
- The search is global over the window: one `S` with `|S| <= k_max` must
  explain every residual cluster together. A per-cluster budget would
  resolve more windows at large d. It is not implemented here, because
  the specified rule is global.
