# Pinball-G: Pinball's rules derived automatically from a circuit

Phase 7, part A. Code: `real_data/pinball_g.py`. Validation: `real_data/validate_generator.py`
(`artifacts/phase7/validation/generator_d{5,7}.json`). Rule descriptions for every case below:
`real_data/describe_rules.py` (`artifacts/phase7/validation/rules_description.json`).

Upstream Pinball (`src/predecoders.py`) is hand-written for Stim's `surface_code:rotated_memory_x` circuit: its
loops hard-code which check is next to which, in which direction a mid-round fault spreads, and where the
boundary is. Google's Willow circuit uses a different gate set (CZ with Hadamards, i.e. the ZXXZ form of the
code), its own gate order, dynamical-decoupling pulses on the data qubits, and a lattice drawn at 45 degrees to
Stim's. Pinball-G does not reuse any of the hand-written geometry. It reads the rules off a detector error
model (DEM, the list of every fault with the detectors it fires).

## Derivation

1. **DEM.** Take a decomposed DEM of the circuit under SI1000-style noise. For Willow this is the DEM the
   benchmark repository uses as its `si1000` rung (the prior shipped with Google's data). It is already
   decomposed into graph-like parts (`^` separators). A DEM rebuilt from the shipped noisy circuit with
   `decompose_errors=True` has exactly the same set of graph-like edges and observable flags (398 / 1,398 /
   2,998 edges at d = 3 / 5 / 7, 13 rounds, no edge in only one of the two); only the probabilities differ, by
   at most 0.0024.
2. **Edges.** Every graph-like component is collected: two-detector edges and one-detector (boundary) edges.
   An edge's probability is the combined probability of all components that contain it; its observable flag
   is the flag carried by the larger share of that probability. In every circuit examined no edge appears with
   both flags, no component has more than two detectors, and the detector graph has exactly two connected
   components, one of which contains all observable-flipping edges.
3. **Geometry.** Each detector gets a check (the measure qubit, from the detector coordinates) and a layer
   (round index; the final data-qubit measurement forms one extra layer). Two checks are *adjacent* if they
   share a data qubit, read from the two-qubit gates of the circuit. Then:

   | Class | Definition |
   |---|---|
   | time | same check, consecutive layers |
   | space | adjacent checks, same layer |
   | spacetime | adjacent checks, consecutive layers |
   | longer | anything else (in practice: non-adjacent checks in consecutive layers, the "hook" of a mid-round fault on a measure qubit) |
   | boundary | one detector |

   An edge spanning more than two layers could not be used by a stream of round pairs and would be dropped
   and counted. None exists in any circuit examined.
4. **Primitives.** One per edge: if both detectors are active, clear both and XOR the edge's observable flag
   into the prediction. A boundary primitive clears one detector and XORs its flag.
5. **Stages.** Order: time, space, spacetime, longer, boundary (Pinball's order). Within a class, primitives
   that share a detector cannot fire in the same stage, so the class is split into conflict-free groups by
   greedy edge colouring, most probable edge first. The colouring is done once on the round-independent
   template (check pair and layer offset), so every round pair uses the same stages, as hardware would.
6. **Stream.** Layers are processed as consecutive pairs (previous, current), exactly as upstream
   `Pinball.decode()`: time(previous, current); space(current); spacetime(previous, current); longer;
   boundary(previous). After the last pair the boundary stage runs on the last layer. Whatever is still set
   afterwards is the residual.

Detector conventions: (i) `obs`, only the detectors in the component connected to the logical observable (one
error type, the Pinball paper's convention); (ii) `all`, every detector. Under (i) the other half of the
detectors is ignored, not resolved.

## What the derivation finds for Google's circuit

Counts are templates (rules per round pair), convention (i), SI1000 prior. They are identical for the X and Z
bases and for the RL-tuned prior.

| | time | space | spacetime | longer (hook) | boundary | stages (time + space + spacetime + longer + boundary) |
|---|---|---|---|---|---|---|
| Willow d = 3 | 4 | 3 | 3 | 2 | 4 | 1 + 2 + 1 + 1 + 1 = 6 |
| Willow d = 5 | 12 | 15 | 15 | 8 | 6 | 1 + 4 + 2 + 1 + 1 = 9 |
| Willow d = 7 | 24 | 35 | 35 | 18 | 8 | 1 + 4 or 5 + 2 + 1 + 1 = 9 or 10 |
| Stim standard d = 3 | 4 | 3 | 3 | 2 | 4 | 6 |
| Stim standard d = 5 | 12 | 15 | 15 | 8 | 6 | 9 |
| Stim standard d = 7 | 24 | 35 | 35 | 18 | 8 | 9 |

With convention (ii) every count doubles except the boundary (18 at d = 5, 32 at d = 7, because every check of
the other type also gets a boundary edge in the first and last layers), and d = 7 needs 10 stages. Rules
derived from Google's RL-tuned prior have the same edges; the different probabilities change the colouring
order, giving 11 stages at d = 7 (5 space, 3 spacetime).

Share of the total edge probability per class, d = 7, convention (i): Willow SI1000 prior: time 41%, space
34%, boundary 15%, spacetime 7%, hook 2%. Stim standard circuit under SI1000: time 47%, space 29%, boundary
15%, spacetime 7%, hook 2%. Willow RL-tuned prior: space 37 to 40%, time 28 to 33%, boundary 15 to 16%,
spacetime 10%, hook 5%.

## How Google's circuit differs from the standard one, as seen by the rules

- **The rule set has the same shape.** Same five classes, same number of templates per class at every
  distance, no new class, no edge spanning more than two layers. The CZ-plus-Hadamard gate set, the
  decoupling pulses, and the different gate order change which direction a hook points and how probable each
  class is. They do not add or remove a kind of rule.
- **Orientation.** Google's lattice is rotated 45 degrees: adjacent same-type checks are displaced by (2, 0) or
  (0, 2) instead of Stim's (2, 2) or (2, -2). The hook connects checks displaced by (2, 2) (X basis) or
  (-2, 2) (Z basis) between consecutive layers, where Stim's is (0, -4). The hand-written index arithmetic
  of upstream Pinball would therefore be wrong on Google's circuit; the derived rules are not affected.
- **Weights.** Space-like edges carry a somewhat larger share of the probability on Willow (34% against 29%
  at d = 7) and time-like a smaller one. Under the RL-tuned prior the shift is larger, and hook and
  spacetime edges are about twice as probable as SI1000 assumes.
- **What the circuit file does not contain.** The ideal circuit has no data-qubit leakage-removal step and
  no noise; the hardware's leakage removal is invisible to the derivation.
- **d = 3.** As in the standard circuit, every check at d = 3 has a boundary edge, so every pattern is
  cleared and coverage is 100% by construction. At d = 3 the predecoder never forwards; its cost shows up
  only as accuracy.

## Validation against upstream Pinball

Standard Stim `rotated_memory_x` circuit, SI1000 at p = 1e-3, d rounds (one isolated block), 20,000 shots,
same shots for both predecoders, X-type detectors (convention i):

| d | upstream Pinball coverage | Pinball-G coverage | resolved by both / only Pinball-G / only upstream / neither | wrong windows, upstream / Pinball-G |
|---|---|---|---|---|
| 5 | 97.63% | 97.80% | 19,498 / 61 / 28 / 413 | 14 / 15 |
| 7 | 92.28% | 92.78% | 18,328 / 228 / 128 / 1,316 | 0 / 0 |

Phase 2 reported 97.6% and 92.4% for upstream Pinball. Pinball-G is 0.2 points (d = 5) and 0.5 points (d = 7)
higher, inside the 1-point tolerance. The paired difference at d = 7 (228 against 128 shots) is larger than
chance, so it is real. Cause, as far as it was traced: the two rule sets contain the same templates (35 space,
35 spacetime, 18 hook, 8 boundary at d = 7, and the same 4 + 2 + 1 stage counts), so the difference is not in
which rules exist. What differs is the order in which conflicting rules get to fire: upstream uses a fixed
direction order (top-right, bottom-right, bottom-left, top-left), Pinball-G puts the most probable edges in
the earliest stage. I did not isolate this by running upstream's order inside Pinball-G, so the attribution
to ordering is by elimination. Where both resolve a window, their predictions differ in 2 of 19,498 windows
at d = 5 and 0 of 18,328 at d = 7. With convention (ii) Pinball-G's coverage on the same shots is 96.7% and
88.5%.
