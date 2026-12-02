# Rescue patterns: primitive ⊕ misread, derived before implementation

Setting: Z-error decoding on the rotated surface code, X-ancilla detector
sites written `a(r)` = (syndrome index a, detector round r). A measurement
error (misread) of ancilla `b` at measurement round `t` flips detectors
`{b(t), b(t+1)}` (both always inside the d+1-round window, since
t ∈ 0..d−1). Combining a primitive's detector pattern P with a misread on
one of its endpoint ancillas means XOR-ing the two sets. A misread can
cancel an endpoint flag `b(t)` in two ways:

- **M+** misread(b @ t): flag moves one round later, `b(t) → b(t+1)`;
- **M−** misread(b @ t−1): flag moves one round earlier, `b(t) → b(t−1)`.

Upstream Pinball patterns (from `src/predecoders.py`):

| P | detector set | correction |
|---|---|---|
| P1 bulk space-like | {top(r), bottom(r)}, diagonal neighbors (rows differ by 1) | shared-edge data qubit |
| P2 boundary/edge | {a(r)}, edge ancilla | fixed boundary-column data qubit |
| P3 spacetime | {top(r−1), bottom(r)} (earlier flag on the *upper* ancilla) | shared-edge data qubit |
| P4 hook | {c(r−1), a(r)}, c two rows above a, same column | two data qubits |
| P5 time-like | {a(r−1), a(r)} | none |

## Enumeration of P ⊕ misread

Every combined pattern below was obtained by moving one endpoint flag of
P one round earlier or later. "Covered free" means an existing primitive
matches the combined pattern **and** applies the same data correction P
would have applied (corrections depend only on the spatial edge, not the
round, so matching shape + edge implies matching correction).

**P1 {top(r), bottom(r)}**
- bottom moved later → {top(r), bottom(r+1)} = **P3 shape, covered free.**
- top moved earlier → {top(r−1), bottom(r)} = **P3 shape, covered free.**
- top moved later → {bottom(r), top(r+1)} → **rescue target R1**.
- bottom moved earlier → {bottom(r−1), top(r)} = R1 shape at t = r−1.

**P2 {a(r)} (boundary)**
- moved either way → a boundary flag at r±1: **covered free** (the edge
  primitive fires one round earlier/later with the identical correction).

**P3 {top(r−1), bottom(r)}**
- top moved later → {top(r), bottom(r)} = **P1 shape, covered free.**
- bottom moved earlier → {top(r−1), bottom(r−1)} = **P1, covered free.**
- top moved earlier → {top(r−2), bottom(r)} → **rescue target R2**.
- bottom moved later → {top(r−1), bottom(r+1)} = R2 shape.

**P4 {c(r−1), a(r)} (hook)**
- c moved later → {c(r), a(r)} → **rescue target R4** (vertical pair,
  same round, two rows apart -- no upstream primitive is same-round
  non-diagonal).
- a moved earlier → {c(r−1), a(r−1)} = R4 shape at t = r−1.
- c moved earlier → {c(r−2), a(r)} → **rescue target R5**.
- a moved later → {c(r−1), a(r+1)} = R5 shape.

**P5 {a(r−1), a(r)} (time-like, i.e. a misread itself)**
- later flag moved later (second misread at (a, r)) →
  {a(r−1), a(r+1)} → **rescue target R3**.
- later flag moved earlier (second misread at (a, r−1)) → both flags
  cancel: double misread at the same site, invisible, nothing to rescue.

**Silent mis-corrections**: none of the P ⊕ misread combinations is
matched by a *different* primitive with a *different* correction. Every
combination either stays unmatched (rescue target, window goes complex)
or is matched with the identical correction. The "covered free" cases
(P1↔P3 interconversion, P2 round-shifted) are why phase 1 found misreads
involved in wrong windows so rarely: the common collisions are
self-healing. (Multi-error pile-ups can still mis-correct, but those are
not a single P ⊕ single misread and are counted in Part A, not here.)

## Rescue targets

| target | residual pattern (both flags observed) | hypothesized misread(s) | action |
|---|---|---|---|
| R1 "down-spacetime" | {bottom(t), top(t+1)}, diagonal pair | top@t (from P1@t) **or** bottom@t (from P1@t+1) | correct shared edge, clear both |
| R2 "gap-spacetime" | {top(t), bottom(t+2)}, diagonal pair | top@t (from P3 ending @t+2... i.e. P3={top(t+1),bottom(t+2)}) **or** bottom@t+1 (from P3={top(t),bottom(t+1)}) | correct shared edge, clear both |
| R3 "gap-timelike" | {a(t), a(t+2)} | a@t **and** a@t+1 (two misreads) | clear both, no correction |
| R4 "vertical hook" | {c(t), a(t)}, two rows apart, same column | c@t−1 (from P4={c(t−1),a(t)}) **or** a@t (from P4={c(t),a(t+1)}) | hook's two-qubit correction, clear both |
| R5 "gap-hook" | {c(t), a(t+2)}, two rows apart, same column | c@t (from P4={c(t+1),a(t+2)}) **or** a@t+1 (from P4={c(t),a(t+1)}) | hook's two-qubit correction, clear both |

**DEM verification**: enumerating every 2-detector error instruction in
the d = 5 and d = 9 DEMs confirms that all of them are same-round
diagonal pairs (P1), time-like pairs (P5), or earlier-*upper* diagonal /
two-row pairs (P3 / P4). None of the five rescue shapes below occurs as
a single DEM error, so a residual flag pair in one of those shapes is
necessarily a multi-error event, and P ⊕ one misread is its lowest-order
explanation.

## Ambiguity and how confidence disambiguates

Each rescue target's *shape* (Δrow, Δround, orientation) is unique: R1
(diag, Δr=1, lower-ancilla-first -- the mirror of P3), R2 (diag, Δr=2),
R3 (same ancilla, Δr=2), R4 (two rows, Δr=0), R5 (two rows, Δr=2). So a
given residual flag pair implies a unique *action*. What stays ambiguous
is *which readout was misread*: every target except R3 has two
hypotheses. Crucially, **both hypotheses demand the identical action**
(the correction depends only on the shared spatial edge), so the
ambiguity is harmless for decoding; confidence is used as a *veto*, not
a chooser: the rescue fires if at least one hypothesized readout has
confidence-of-misread above `rescue_threshold` (for R3: both of its two
hypothesized misreads, since the pattern requires two). The remaining
ambiguity only affects the ground-truth audit (which hypothesis was
"the" misread), where we check whether *any* hypothesized readout was
truly misread.

## Confirmation policy (implementation choice)

The task sketch allows rescuing an active flag `s` against an *inactive*
partner with no further evidence, clearing the moved flag only "if it is
active". We instead require the **full two-flag residual pattern** (the
moved flag must be observed): an unconfirmed rescue fires whenever any of
~8-10 neighboring readouts looks borderline, which at threshold 0.01
means ~10 x 4.5% ≈ 40% of leftover flags would be falsely rescued at
f_hard = 0. Requiring the second flag makes a false rescue need a
borderline readout *and* a coincidentally matching active flag. The cost
is missing rescues whose moved flag was itself consumed by another
primitive; those windows simply stay complex, which is the safe outcome.

## Stage structure (for the hardware argument)

Stage R runs once, after all standard Pinball stages, on the residual
syndrome window: collect all candidate matches (pairwise over active
flags, ~O(k^2) with k = residual weight), then apply only matches that
share no flag with any other candidate (conflicted flags are left
active, forwarding the window). This is a single extra pipeline stage
with the same local-neighborhood structure as the existing primitives
(R1/R2 use the same diagonal neighbor links as P1/P3; R4/R5 the same
two-row links as P4; R3 is purely local in time), plus a one-pass
conflict filter. We do not iterate stage R; serializing repeated passes
was not needed (conflicts are rare) and would add latency.
