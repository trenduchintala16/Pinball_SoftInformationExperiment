# Phase 5: cluster definitions

Written before any phase-5 code or data (2026-12-09). Every definition
below is implemented in `src/clusters.py`; each one lists its limitation.

## Graph

- **Window.** One isolated memory-X experiment of `d` rounds: `d + 1`
  detector rounds (0..d), `ns = (d+1)(d-1)/2` X-ancilla detectors per
  round, `N = (d+1) ns` X detectors in total. This is the phase 1-3 window.
- **Matching graph.** The graph PyMatching builds from the decomposed
  circuit-level DEM (`pymatching.Matching(dem).edges()`), restricted to
  X detectors (the ones in the shipped `detectors_to_syndromes` map).
  The X and Z halves share no edge (checked when the graph is built), so
  restricting loses nothing for the X observable. Edges include time-like,
  space-like, space-time diagonal and hook edges, plus boundary edges.
  Only boundary edges flip the observable (also checked at build time).
- **Node index.** `n = round * ns + syndrome_index`.

## Distance

- `hop(u, v)`: unweighted shortest-path length (edge count) between two
  X detectors, computed on the graph **without** the boundary node.
- `hop_b(u)`: unweighted shortest-path length from `u` to the spatial
  boundary node (1 for a detector that has a boundary edge).
- The boundary is a node only for `hop_b`. If paths between two detectors
  were allowed to pass through the boundary node, every pair of
  near-boundary detectors would be "close" (at most `hop_b(u) + hop_b(v)`),
  which would merge unrelated clusters on opposite edges of the patch.
- Hop distances are cached per code distance in `cache/phase5/` (they do
  not depend on `p`). Weighted distances (log-likelihood weights, used only
  by the brute-force local decoder) are cached per `(d, p)`.
- *Limitation.* Hop count ignores edge weights. A hook or diagonal edge
  counts the same as a time-like edge although the time-like edge is
  several times more likely. A weighted radius would be a tighter notion of
  "near"; hop count is what a hardware neighbourhood test can evaluate.

## Residual

- **Upstream residual.** The detectors still set in the syndrome batch
  after `Pinball.decode_batch` returns. Pinball's own data corrections are
  kept; their effect on the observable is the parity of the left data
  column (upstream `is_logical_error`).
- **`[syn f=0.6]` residual.** The same after Pinball + stage R
  (`PinballSoftRescue`, threshold 0.001) with the synthetic soft model at
  `f_hard = 0.6`. Its matched baseline is Pinball + R, not upstream.
- *Limitation.* The residual is defined by upstream's greedy primitive
  order. A flag Pinball paired wrongly is gone from the residual, and no
  mechanism in this phase can undo that pairing.

## Cluster

- Connected components of the residual flags under the relation
  `hop(u, v) <= g_link`. Default `g_link = 2`; `g_link = 3` is also
  reported in D1 and D2.
- Per cluster: number of flags; temporal extent (last round minus first
  round); spatial extent (largest difference in either stim detector
  coordinate, divided by 2, which is the lattice step between X ancillas
  sharing a data qubit); diameter (largest pairwise hop).
- `d_other`: smallest hop from any flag of the cluster to any residual
  flag outside it ("none" if it is the only cluster).
- `d_bdry`: smallest `hop_b` over the cluster's flags.
- `t_edge = min(first round, d - last round)`: rounds between the cluster
  and the window's first or last detector round (0 = touches it).
- *Limitation.* Single linkage: a long thin chain of flags is one cluster
  regardless of length.

## Isolation and boundary cases

- **g-isolated (from other flags):** `d_other > g`. With `g = g_link`
  this holds for every cluster by construction.
- **Time-edge cluster:** `t_edge < g`, i.e. the cluster has a flag in
  rounds `0..g-1` or `d-g+1..d`. Reasoning: the unseen detector layer just
  outside the window (round -1 or d+1) is at hop `t_edge + 1` from the
  cluster, so `t_edge + 1 <= g` is exactly "an unseen detector lies within
  g". This uses the same convention as `d_bdry <= g`. **A time-edge cluster
  is never treated as isolated.**
  - The literal alternative reading (`t_edge <= g`) is one round stricter
    on each side. It is not used.
  - *Limitation 1.* For `g >= (d+1)/2` every round is a time-edge round
    and nothing is isolated: g = 4 at d = 7, g = 6 at d <= 11.
  - *Limitation 2.* In the isolated-window experiments used here the time
    edges are closed (round 0 follows a known initial state, round d is the
    data readout). The time-edge rule is therefore conservative for these
    experiments; it is there because a deployed window has neighbours. Each
    LocalDecode result is also reported with the rule switched off
    (`te=off`), as a sensitivity analysis that applies only to isolated
    windows. `te=off` settings are never eligible for "best" or for the
    decision rule.
- **Spatial-boundary cluster:** `d_bdry <= g`. Reported separately. Such a
  cluster may still be isolated and decoded locally: the boundary is a
  legitimate matching partner and the local decoder may match to it.
- **Qualifying cluster for LocalDecode(k, g):** at most `k` flags,
  `d_other > g`, and not a time-edge cluster (and, in a strict variant,
  no locality violation, defined below).

## Local decoding and locality

- A cluster is decoded alone by PyMatching on the full window graph with
  only that cluster's flags set. The matched edges give the predicted
  observable flip (parity of observable-carrying boundary edges used),
  the total weight, and the **excursion**: the largest hop distance from
  any detector on a matched path to the nearest flag of the cluster.
- **Locality violation at radius r:** excursion > r. Two radii:
  `r = g` and `r = floor(g/2)` (hop counts are integers, so g = 3 gives 1).
  In a strict variant a violating cluster does not qualify.
- *Limitation.* A lone flag far from the boundary always has excursion
  about `hop_b - 1`, so strictness mostly removes singletons matched to a
  distant boundary.
- *Why isolation at a fixed g is not a proof of exactness.* Decoding a
  cluster alone equals the full decoder only if no cheaper matching joins
  it to something else. Two lone flags `A`, `B` with
  `hop(A,B) < hop_b(A) + hop_b(B)` are matched to each other by the full
  decoder, but each goes to its own boundary when decoded alone. If those
  are opposite boundaries the two answers differ by a logical operator.
  This needs `g < d_bdry(A) + d_bdry(B)`, which a fixed small `g` does not
  exclude on a patch wider than about `2g`. D3 and D5 measure how often it
  happens.

## Partial forwarding

- **Region of a cluster with margin m:** all X detectors within hop `m` of
  any flag of the cluster. Data sent = number of detector bits in the
  region. With address overhead: plus `2*ceil(log2 d) + ceil(log2(d+1))`
  bits per region.
- **What the room-temperature decoder does:** it knows the full window
  graph and decodes each forwarded cluster independently (that cluster's
  flags set, everything else zero).
- **The margin does not change the decoded outcome in this model.** What
  is sent is the residual, and every detector in the margin of a cluster is
  zero by construction (`m <= g_link`). The margin therefore carries no
  information beyond the flags. What `m` does control is whether the
  matched paths fit inside the region sent ("containment", excursion <= m),
  which is what a decoder restricted to the region would need. D2 reports
  containment per `m`.
- *Limitation of the address model.* One address per region does not
  describe the shape of a multi-flag region. As a self-describing
  baseline, D2 also reports the **flag list** encoding: one address per
  residual flag and nothing else.
- **Upstream data per forwarded window:** all `N` X-detector bits. The
  Z-detector half is left out on both sides of every ratio.

## Outcomes compared

For every window, with `pin` = observable parity of Pinball's corrections:

| name | prediction |
|---|---|
| full MWPM | MWPM on the unmodified detectors |
| upstream + MWPM | `pin` if no residual, else full MWPM |
| joint residual | `pin` xor MWPM on the whole residual (reference only) |
| PartialForward | `pin` xor (xor over clusters of the independent decode) |
| LocalDecode | PartialForward's prediction if every cluster qualifies, else full MWPM |
| Hybrid | PartialForward's prediction (local and room-temperature decodes are the same computation) |

- **Wrong window (phase-3 convention, "gross"):** a window the predecoder
  resolves without forwarding and whose prediction differs from the true
  observable. *New* wrong windows are those among windows the matched
  baseline forwarded.
- **Paired end-to-end discordants:** `b` = windows where the variant is
  wrong and the matched baseline (baseline predecoder + MWPM) is right;
  `c` = the reverse. `b` counts harm the variant causes that the existing
  system would not.
