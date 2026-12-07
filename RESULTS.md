# Time-like false positives in Pinball and soft-information gating

This fork of [aknapen/Pinball](https://github.com/aknapen/Pinball) (HPCA 2026,
arXiv:2512.09807) tests two hypotheses about the predecoder's most common
primitive, the time-like clear (`Predecoder._clear_measurement_errors`),
which fires whenever the same ancilla's syndrome is active in two
consecutive rounds, clears both bits, and applies no data correction:

- **H1.** The rate at which Pinball mis-resolves a window via a time-like
  false positive grows polynomially with d (roughly d^3 p^2), so a floor
  that is "slight" at d = 7 may dominate at d >= 15 where the code's own
  LER is exponentially small.
- **H2.** A per-readout confidence derived from analog IQ readout (soft
  information, Pattison et al. arXiv:2107.13589; Ali et al.
  arXiv:2403.00706) can block a large fraction of those false positives at
  small cost in true positives.

All new code lives in new files (`src/ground_truth.py`,
`src/soft_readout.py`, `src/predecoders_soft.py`, `src/instrumented.py`,
`experiments/timelike_census.py`, `experiments/timelike_gate_sweep.py`,
`experiments/ler_softgate.py`, `experiments/make_plots.py`, `tests/`);
the upstream sources are unmodified.

**TL;DR.** Time-like false-positive *firings* do grow as ~d^3 (H1's
premise), but windows mis-resolved because of them *fall* steeply with d
(slope ~ -8 at p = 1e-3, zero events in 2M shots at d = 11) because
dangerous coincidences almost always leave residual syndromes and get
forwarded to MWPM -- H1's floor does not exist, and mis-resolutions decay
faster than the code's own LER. The soft gate works exactly as a
classifier (≈90% of FP matches blocked for ≈1% of TPs at threshold
0.001) but recovers only ~20-40% of Pinball's end-to-end LER excess at
d = 3-5 and nothing at d >= 7, because most of Pinball's wrong windows
are caused by its space-like/edge primitives, not the time-like clear --
H2 is confirmed at the firing level and rejected as an LER fix.

## Setup

- Hardware: 96 CPUs (`cpu_count() = 96`), experiments use 95 worker
  processes, mirroring upstream's multiprocessing layout.
- Python 3.12 conda environment (upstream's pinned `numba` does not build
  on Python 3.14), `pip install -r requirements.txt` unchanged.
- Upstream smoke test reproduced:
  `cd experiments && python3 logical_error_rate.py -d 3 -e 0.001 -p Pinball -n 10000`
  gave LER 4.3e-3 with 100% L1 coverage in 4.5 s.
- Tests: `pytest tests/` (6 tests) verify among other things that
  `PinballSoftGate(threshold=0)` and the instrumented wrappers reproduce
  upstream `Pinball` **bit for bit** on identical samples at
  (d, p) in {(3, 1e-3), (5, 1e-3), (7, 2e-3)}.

## Ground truth for measurement errors (`src/ground_truth.py`)

Every DEM error instruction of the memory-X circuit (SI1000 noise, qLDPC
`SI1000NoiseModel`) is classified once per distance (the instruction list
is independent of p) by its X-detector footprint:

| class | definition |
|---|---|
| `pure_meas` | single-component instruction flipping exactly {D(a,r), D(a,r+1)}, no data-qubit entry, no observable flip: an effective readout flip of ancilla a at round r |
| `timelike_benign` | *decomposed composite* instruction (e.g. targets `D4 L0 ^ D0 L0`) whose net X footprint is a time-like pair and whose observable crossings cancel; the physical fault is a data error, the readout was faithful, but clearing the pair with no correction is still logically correct |
| `timelike_obs` | time-like footprint with a *net* (odd-parity) observable flip; **verified empty** in every DEM studied (d = 3..15) |
| `spacelike`, `boundary`, `spacetime`, `hook`, `z_only`, `other` | as in the paper's taxonomy |

A shot's misread readouts are the (a, r) sites hit by an odd number of
`pure_meas` instructions.

Two classification pitfalls worth recording:

1. **Observable flips must be counted by parity.** A decomposed
   instruction like `D4 L0 ^ D0 L0` (two boundary edges) *looks* like a
   time-like edge that flips the observable, but the two L0 crossings
   cancel. Treating `any(L0)` as a flip wrongly predicts that Pinball
   mis-corrects every such clear; upstream's own `l1_statistics.py`
   (99.998 % L1 accuracy at d = 9, p = 1e-3) refutes that, and the parity
   rule reproduces upstream behavior exactly.
2. **The DEM merges non-readout faults into the time-like edge.** The
   per-site `pure_meas` probability is ~7.5p, not the 5p readout flip:
   reset errors (2p) and ancilla faults share the footprint. This matters
   for the soft model below.

## Soft-information model (`src/soft_readout.py`)

Readout is modeled as a projected 1D Gaussian soft outcome z ~ N(+mu, 1)
thresholded at 0, with mu calibrated per p so that the misclassification
probability Phi(-mu) equals the SI1000 measurement-flip probability **5p**
(qLDPC 0.2.6 `qldpc/circuits/noise_model.py`, line 609:
`readout_error=p * 5`). For each shot, correct readouts draw z from the
correct-side truncated Gaussian and misread readouts (per ground truth)
from the wrong side, so hard outcomes stay exactly what the DEM sample
produced. Confidence of misread = P(misclassified | z) =
1 / (1 + exp(2 mu |z|)) in (0, 0.5].

Limitations (also in the module docstring): no amplitude damping, no
leakage, symmetric unit-variance clusters; and because the DEM's
time-like edge (~7.5p) includes ~2.5p of reset/ancilla faults that real
soft information could *not* flag (the readout itself is confident), this
model over-credits soft information; measured benefits are upper bounds.

## Soft-gated Pinball (`src/predecoders_soft.py`)

`PinballSoftGate(d, batch, threshold)` overrides only
`_clear_measurement_errors`: the time-like primitive fires only when the
confidence-of-misread of the round i-1 readout exceeds `threshold`.
`threshold = 0` reproduces upstream Pinball bit for bit (pytest-verified).

One structural caveat found while testing: at **edge ancillas** (odd rows,
column 0; even rows, last column) a *blocked* time-like pattern is not
forwarded -- the edge primitive consumes the two leftover bits in
consecutive rounds with two cancelling data corrections, so the window
resolves exactly as if the clear had fired. At d = 3 *every* X ancilla is
an edge ancilla. Gating is therefore only meaningful at bulk ancillas.

## Experiment 1: false-positive census (`experiments/timelike_census.py`)

Grid: d in {3, 5, 7, 9, 11, 15} x p in {1e-4, 2e-4, 5e-4, 1e-3}, upstream
(hard) Pinball, one window = d+1 detector rounds, every time-like firing
checked against ground truth. Shots per point: 500 k (d <= 7), 2 M
(d = 9, 11), 1 M (d = 15) -- the census is cheap enough that the planned
200 k was raised, not lowered. Runtimes per point: 1-19 s (d <= 7),
66-242 s (d = 9, 11), 272-292 s (d = 15); whole census ~25 min of the
3 h budget.

**Time-like false positives per window** (and FP share of all time-like
firings):

| d | p=1e-4 | p=2e-4 | p=5e-4 | p=1e-3 |
|---|---|---|---|---|
| 3 | 7.04e-4 (7.4%) | 1.33e-3 (7.0%) | 3.71e-3 (7.9%) | 7.57e-3 (8.4%) |
| 5 | 3.45e-3 (7.1%) | 6.81e-3 (7.2%) | 1.75e-2 (7.5%) | 3.62e-2 (8.1%) |
| 7 | 9.92e-3 (7.3%) | 1.96e-2 (7.3%) | 5.00e-2 (7.7%) | 1.02e-1 (8.2%) |
| 9 | 2.14e-2 (7.4%) | 4.30e-2 (7.5%) | 1.09e-1 (7.8%) | 2.21e-1 (8.3%) |
| 11 | 3.99e-2 (7.5%) | 8.04e-2 (7.6%) | 2.01e-1 (7.9%) | 4.10e-1 (8.4%) |
| 15 | 1.05e-1 (7.7%) | 2.09e-1 (7.8%) | 5.21e-1 (8.0%) | 1.06e+0 (8.5%) |

Log-log slope of FP rate vs d: **+3.11, +3.14, +3.08, +3.07** for
p = 1e-4 ... 1e-3. The d^3 growth hypothesized in H1 is exactly what the
firing counts do (sites ~ d^2 per round x d rounds). The FP *fraction*
is flat at 7-8.5% of all time-like firings.

**But the false positives are overwhelmingly harmless.** 84-99% of FPs
(rising toward low p) are `timelike_benign` DEM errors: data faults whose
decomposed footprint happens to be a time-like pair with cancelling
observable crossings, which the time-like clear resolves *correctly*.
They are false positives only in the readout sense (the readout was
faithful), not in the correction sense. The remaining FPs are genuine
coincidences (boundary/space-like/spacetime/hook errors overlapping the
two detectors, or measurement errors at a misaligned offset).

**Mis-resolved windows per shot** (count in parentheses; `<` entries are
95% CL upper bounds from zero observed events):

| d | p=1e-4 | p=2e-4 | p=5e-4 | p=1e-3 |
|---|---|---|---|---|
| 3 | 2.40e-5 (12) | 1.60e-4 (80) | 9.14e-4 (457) | 3.71e-3 (1854) |
| 5 | <6.0e-6 (0) | 4.0e-6 (2) | 4.40e-5 (22) | 3.80e-4 (190) |
| 7 | <6.0e-6 (0) | <6.0e-6 (0) | <6.0e-6 (0) | 1.20e-5 (6) |
| 9 | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) | 5.0e-7 (1) |
| 11 | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) |
| 15 | <3.0e-6 (0) | <3.0e-6 (0) | <3.0e-6 (0) | <3.0e-6 (0) |

At p = 1e-3 the fitted log-log slope over d = 3..9 is **-8.0**: the
mis-resolved-window rate *decreases* steeply with distance, the opposite
of H1's d^3 p^2 floor. The mechanism is Pinball's own forwarding filter:
a coincidence that fools the time-like primitive almost always leaves
residual syndromes elsewhere in the window, so the window is flagged
complex and sent to MWPM (forwarded fraction at p = 1e-3: 0% at d = 3
up to 60.5% at d = 15). H1's d^3 p^2 extrapolation would predict a
mis-resolution rate of ~3e-3 per window at d = 15, p = 1e-3; the measured
95% upper bound is 3e-6 -- three orders of magnitude lower.

**Time-like FPs are also not the dominant cause of the mis-resolutions
that do happen.** Among resolved-wrongly windows, the share containing at
least one time-like FP is 8-12% at d = 3, 20-27% at d = 5, and 17% at
d = 7 (p = 1e-3). The primitive sets that fired in wrong windows are
dominated by `space_edge` / `space_bulk` (+combinations): the greedy
space-like pairing and edge-boundary choices, not the time-like clear.
See `artifacts/census/*.json` for full breakdowns and
`artifacts/plots/census_misresolved_vs_d.png`,
`artifacts/plots/census_fp_rate_vs_d.png`.

## Experiment 2: gate sweep (`experiments/timelike_gate_sweep.py`)

Grid: d in {3, 5, 7, 9} x p in {2e-4, 5e-4, 1e-3}, 200 k shots per point,
12 thresholds in [0, 0.5] (0 = upstream Pinball, 0.5 = time-like primitive
disabled), identical samples and identical synthetic analog readouts
across thresholds. Runtimes 1-161 s per point (~11 min total).

**The gate is an excellent classifier of its own firing opportunities**,
as the Gaussian model predicts: at threshold 0.001 it blocks 89-97% of
false-positive pattern matches while losing only ~1% of true positives,
across every (d, p).

**Best threshold under the <= 2 pp coverage-drop constraint:**

| d | p | best t | coverage (t=0 -> best) | wrong windows (t=0 -> best) | FP blocked | TP lost |
|---|---|---|---|---|---|---|
| 3 | 2e-4 | 0.001 | 100.00 -> 100.00% | 39 -> 36 | 97.4% | 1.0% |
| 3 | 5e-4 | 0.001 | 100.00 -> 100.00% | 158 -> 148 | 93.2% | 1.1% |
| 3 | 1e-3 | 0.001 | 100.00 -> 100.00% | 743 -> 691 | 88.8% | 0.9% |
| 5 | 2e-4 | 0 (no gate) | -- | 1 -> 1 | -- | -- |
| 5 | 5e-4 | 0.001 | 99.36 -> 98.60% | 9 -> 8 | 94.2% | 1.1% |
| 5 | 1e-3 | 0.001 | 97.59 -> 96.38% | 56 -> 44 | 89.7% | 0.9% |
| 7 | all | 0 (no gate) | -- | 0/0/4 unchanged | -- | -- |
| 9 | all | 0 (no gate) | -- | 0 unchanged | -- | -- |

Reading the d = 5, p = 1e-3 threshold curve in full
(`artifacts/gate_sweep/d=5_e=0.0010.json`): wrong windows drop 56 -> 44
(-21%) already at t = 0.001 and never improve further; every larger
threshold only erodes coverage (97.6% at t = 0 down to 78.0% with the
primitive disabled) and eventually *increases* wrong windows (62 at
t = 0.5), because blocked true positives leave measurement-error syndromes
that the space-like primitives then mis-pair. Fully disabling the
time-like primitive is strictly worse than hard Pinball -- the primitive,
false positives included, is a large net win.

Three structural reasons cap the gate's usefulness:

1. Most blocked FPs were `timelike_benign`, i.e. clears that were already
   correct; blocking them costs coverage (bulk ancillas) or is a no-op
   (edge ancillas, where the edge primitive consumes the pattern with
   cancelling corrections).
2. The mis-resolutions that remain are mostly caused by space-like/edge
   primitives, which the gate does not touch.
3. At d >= 7 there is almost nothing left to fix (wrong windows are
   already at the 1e-5 level or below), so the best threshold under the
   coverage constraint is 0: *do not gate*.

Plots: `artifacts/plots/sweep_fp_vs_tp.png`,
`artifacts/plots/sweep_coverage_vs_accuracy.png`.

## Experiment 3: end-to-end logical error rate (`experiments/ler_softgate.py`)

Run because Experiment 2 found a meaningful (-21%) mis-resolution drop at
d = 5, p = 1e-3. All three schemes decode the *same* shots (paired
comparison). Threshold t = 0.001 everywhere -- the per-point best at
d = 3, 5; at d = 7 the sweep's best was 0 (no gate), so the d = 7 rows
measure what uniform deployment of the gate would cost there. Shot counts
were sized for >= 100 errors where feasible, capped at 10 M per point.

| d | p | shots | Pinball+MWPM | SoftGate+MWPM | MWPM-only | Pinball excess | gap closed by gate |
|---|---|---|---|---|---|---|---|
| 3 | 2e-4 | 2 M | 1.60e-4 (319) | 1.51e-4 (302) | 1.37e-4 (274) | +16% | 38% |
| 3 | 5e-4 | 2 M | 9.27e-4 (1853) | 8.86e-4 (1772) | 7.88e-4 (1576) | +18% | 29% |
| 3 | 1e-3 | 2 M | 3.60e-3 (7198) | 3.40e-3 (6807) | 3.07e-3 (6140) | +17% | 37% |
| 5 | 2e-4 | 10 M | 8.4e-6 (84) | 8.5e-6 (85) | 5.1e-6 (51) | +65% | 0% (within noise) |
| 5 | 5e-4 | 4 M | 9.85e-5 (394) | 9.38e-5 (375) | 7.95e-5 (318) | +24% | 25% |
| 5 | 1e-3 | 4 M | 7.75e-4 (3098) | 7.50e-4 (3000) | 6.48e-4 (2593) | +19% | 19% |
| 7 | 2e-4 | 10 M | 0 errors in any scheme (stated cap reached) | | | -- | -- |
| 7 | 5e-4 | 10 M | 7.2e-6 (72) | 6.8e-6 (68) | 6.5e-6 (65) | +11% | ~50% (within 1 sigma) |
| 7 | 1e-3 | 5 M | 1.15e-4 (576) | 1.12e-4 (561) | 1.09e-4 (546) | +5% | ~50% (within 1.5 sigma) |

(Parenthesized values are raw logical-error counts; +X% is Pinball+MWPM
relative to MWPM-only.)

The success criterion -- SoftGate+MWPM matching or beating MWPM-only in
the regime of the paper's slight increase -- is **not met**. The gate
reliably recovers ~20-40% of Pinball's LER excess at d = 3-5 at
negligible coverage cost there, but never closes the gap, because most of
the excess comes from space-like/edge mis-pairings, not from time-like
false positives (Experiment 1). At d = 5, p = 2e-4, where Pinball's
*relative* excess is largest (+65%), the gate does nothing measurable --
consistent with the census, which attributes the d = 5 low-p wrong
windows mainly to non-time-like primitives. At d = 7 the uniform
t = 0.001 gate also costs 1.3-4.7 pp of coverage (92.4% -> 87.7% at
p = 1e-3), confirming the sweep's verdict that gating should simply be
off at d >= 7.

A useful reference point from the paired data: Pinball's end-to-end
excess over MWPM-only *shrinks* with distance at p = 1e-3 (+17% at d = 3,
+19% at d = 5, +5% at d = 7), as the forwarding filter absorbs an
ever-larger share of the dangerous windows.

Plot: `artifacts/plots/ler_vs_p.png`.

## Conclusions

**H1 -- rejected in its conclusion, confirmed in its premise.** Time-like
false-positive *firings* do grow polynomially exactly as hypothesized:
their per-window rate scales as ~d^3.1 at every p (site count x rounds x
coincidence probability), and the FP share of all time-like firings is a
steady 7-8.5%. But the quantity that matters -- windows Pinball resolves
locally *and wrongly* -- moves in the opposite direction: at p = 1e-3 it
falls from 3.7e-3 (d = 3) to 5e-7 (d = 9) with log-log slope -8.0, and is
bounded below 1.5e-6 / 3e-6 at d = 11 / 15 (2 M / 1 M shots, zero events).
H1's d^3 p^2 floor would predict ~3e-3 at d = 15, p = 1e-3 -- three
orders of magnitude above the measured bound. The mis-resolution rate
also falls *faster* than the code's own LER (MWPM-only slope over the
same range is about -3.9), so there is no crossover at large d: Pinball's
mis-resolutions become relatively less important, not more. Two
mechanisms explain this: (i) 84-99% of time-like FPs fire on
`timelike_benign` DEM errors that the clear resolves correctly by
construction; (ii) genuinely dangerous coincidences almost always leave
residual syndromes, so the window is flagged complex and forwarded to
MWPM -- the forwarding filter is what kills the floor. The cost of that
protection appears instead as *coverage*, which collapses at large d and
high p (60.5% of windows forwarded at d = 15, p = 1e-3), eroding the
bandwidth savings Pinball exists to provide -- but that is a throughput
effect, not an error floor.

**H2 -- confirmed as a classifier, rejected as an LER fix.** The
soft-information gate does precisely what was hypothesized at the firing
level: at threshold 0.001 it blocks 89-97% of false-positive time-like
matches for ~1% of true positives, uniformly across (d, p). It reduces
mis-resolved windows by 7% (d = 3) to 21% (d = 5) at < 1.3 pp coverage
cost, and recovers ~20-40% of Pinball's end-to-end LER excess at d = 3-5.
It does not, and structurally cannot, bring Pinball+MWPM to MWPM-only
parity, because (i) the majority of Pinball's mis-resolutions are caused
by the space-like/edge primitives the gate does not touch (only 8-27% of
wrong windows contain any time-like FP), (ii) most blocked FPs were
benign clears, so blocking them buys nothing and costs coverage at bulk
ancillas, and (iii) at edge ancillas a blocked pattern is silently
consumed by the edge primitive with cancelling corrections, so the gate
has no effect there at all (at d = 3, every X ancilla is an edge
ancilla). At d >= 7 the optimal policy under a 2 pp coverage budget is to
not gate at all. These numbers are, moreover, *upper bounds* on the
benefit: the synthetic soft model credits the gate with flagging the
~2.5p/7.5p of time-like edges caused by reset/ancilla faults, which real
IQ soft information cannot see.

**Bottom line.** Pinball's time-like primitive is not the weak point the
hypotheses assumed: its false positives are mostly benign, its dangerous
coincidences are caught by the forwarding filter, and its contribution to
the paper's slight LER increase at d <= 7, p <= 1e-3 is secondary to the
greedy space-like/edge primitives. Readout soft information, if added to
Pinball, would be better spent gating or re-ranking the *space-like*
primitives (or recovering coverage at large d) than gating the time-like
clear.

## Compute budget

Total experiment wall time ~70 min on 96 CPUs (95 workers), inside the
3 h budget; shot counts were *raised* above the plan (census 500 k-2 M
vs the planned 200 k) rather than shrunk, and d = 15 was kept.
Per-point runtimes and exact shot counts are in every JSON under
`artifacts/` and in the tables above.

## Commands run

Environment (upstream's pinned numba needs Python < 3.14):

```bash
conda create -n pinball python=3.12 -y
conda run -n pinball pip install -r requirements.txt
conda run -n pinball python -m pytest tests/        # 6 passed
cd experiments
conda run -n pinball python3 logical_error_rate.py -d 3 -e 0.001 -p Pinball -n 10000   # upstream smoke test, 4.5 s
```

Experiment 1 (census; ~25 min total):

```bash
conda run -n pinball python3 timelike_census.py -d 3 5 7 -n 500000      # 1-19 s/point
conda run -n pinball python3 timelike_census.py -d 9 11 -n 2000000      # 66-242 s/point
conda run -n pinball python3 timelike_census.py -d 15 -n 1000000        # 272-292 s/point
```

Experiment 2 (gate sweep; ~11 min total):

```bash
conda run -n pinball python3 timelike_gate_sweep.py                     # d 3 5 7 9, p 2e-4 5e-4 1e-3, 200k shots, 12 thresholds
```

Experiment 3 (end-to-end LER; ~21 min total):

```bash
conda run -n pinball python3 ler_softgate.py -d 3 -e 0.0002 0.0005 0.001 -n 2000000  -t 0.001   # 2-5 s/point
conda run -n pinball python3 ler_softgate.py -d 5 -e 0.0005 0.001       -n 4000000  -t 0.001   # 48-76 s/point
conda run -n pinball python3 ler_softgate.py -d 5 -e 0.0002             -n 10000000 -t 0.001   # 59 s
conda run -n pinball python3 ler_softgate.py -d 7 -e 0.001              -n 5000000  -t 0.001   # 305 s
conda run -n pinball python3 ler_softgate.py -d 7 -e 0.0002 0.0005      -n 10000000 -t 0.001   # 292-460 s
```

Plots:

```bash
conda run -n pinball python3 make_plots.py
```

---

# Phase 2 (branch `soft-rescue`)

Phase 2 asks three questions on top of the phase-1 infrastructure:
**(A)** of the space-like/edge firings that produce wrong windows, how
many involved a misread -- can confidence fix accuracy at all;
**(B)** can confidence be used the other way, to resolve *more* windows
locally (coverage, Pinball's real weakness at large d and p); and
**(C)** do the Part B conclusions survive a readout model calibrated
from published, measured parameters.

**The `f_hard` robustness knob.** Phase 1's headline confidence numbers
(~90% of false time-like matches blocked for ~1% of true ones) are a
property of the synthetic Gaussian model, in which every misread is
near-threshold *by construction* -- they are optimistic upper bounds,
not hardware findings. `src/soft_readout.py` now takes `f_hard`: the
fraction of misreads whose analog value is drawn from the mirrored
*confident* wrong-cluster distribution (decay during readout, leakage),
carrying no confidence signal at all. `f_hard = 0` is bit-identical to
phase 1 (pytest-enforced); every phase-2 experiment reports
f_hard in {0, 0.3, 0.6}. All phase-1 confidence numbers should be read
as f_hard = 0.

## Part A: are misreads involved in Pinball's wrong windows?

`experiments/wrong_window_census.py` decodes with a fully instrumented
upstream-equivalent Pinball (`src/instrumented_detail.py`,
pytest-verified bit-for-bit, firing log provably accounts for every
correction) and audits each firing in every wrong window against the
sampled DEM errors touching its consumed detectors. A firing is
*mismatched* when those errors are not of the class the primitive is
designed for; it *involves a misread* when a PURE_MEAS error touches its
consumed detectors. Shots were sized for >= 300 wrong windows per point
where phase-1 rates allowed (see table; the d = 5, p = 2e-4 and
d = 7, p <= 5e-4 points are capped; d = 7, p = 2e-4 produced a single
wrong window in 30 M shots and is reported only for completeness).

| d | p | shots | wrong | % with misread involved | mismatched-primitive windows (share with misread) |
|---|---|---|---|---|---|
| 3 | 2e-4 | 2 M | 282 | **41%** | edge 205 (56%), bulk 111 (46%), spacetime 53 (43%), timelike 27 (4%) |
| 3 | 5e-4 | 0.4 M | 336 | **35%** | edge 255 (46%), bulk 128 (49%), spacetime 50 (42%), timelike 38 (5%) |
| 3 | 1e-3 | 0.1 M | 355 | **38%** | edge 259 (50%), bulk 141 (48%), spacetime 50 (34%), timelike 38 (11%) |
| 5 | 2e-4 | 30 M | 128 | **31%** | edge 114 (30%), bulk 110 (35%), spacetime 28 (32%), timelike 12 (0%) |
| 5 | 5e-4 | 8 M | 443 | **42%** | edge 390 (41%), bulk 374 (41%), spacetime 125 (40%), timelike 62 (13%) |
| 5 | 1e-3 | 1 M | 368 | **48%** | edge 300 (44%), bulk 315 (48%), spacetime 124 (31%), timelike 67 (21%) |
| 7 | 2e-4 | 30 M | 1 | 0% | (single event) |
| 7 | 5e-4 | 40 M | 52 | **60%** | edge 47 (49%), bulk 49 (63%), spacetime 24 (29%), timelike 9 (11%) |
| 7 | 1e-3 | 25 M | 492 | **62%** | edge 408 (51%), bulk 443 (58%), spacetime 270 (37%), timelike 106 (19%) |

(Window counts per primitive overlap: a wrong window usually has several
mismatched firings. The parenthesized share is, within windows where
that primitive mismatched, the fraction where a misread touched it.)

Two surprises relative to phase 1:

1. **Misreads are involved in far more wrong windows than the time-like
   view suggested** -- 31-48% at d = 3-5 and 60-62% at d = 7, vs the
   8-27% of wrong windows containing a time-like false positive. The
   misreads enter through the *space-like and edge* primitives: a
   misread deletes or displaces one flag of a real pattern, and the
   greedy spatial pairing then consumes the leftovers wrongly.
2. **The involvement grows with d**: pure data-chain blunders
   increasingly leave residuals and get forwarded, while
   misread-assisted mispairings still resolve cleanly (and wrongly).

At the firing level, misreads touch 30-50% of mismatched `space_bulk`
firings and 22-46% of mismatched `space_edge` firings -- both far above
the 25% bar the task set for trying confidence gates, so both gates were
swept (`experiments/edge_gate_sweep.py --primitive edge|bulk`).

Edge-flag confidence distributions (d = 5, p = 1e-3, histograms in
`artifacts/wrong_census/*.json`): among *matched* (boundary-caused) edge
firings, 5.5% of flags have confidence-of-misread > 0.01; among
*mismatched* ones, 33% (f_hard = 0), 25% (0.3), 17% (0.6). The
distributions separate, but weakly -- most mismatched edge firings fire
on flags whose readouts were fine (the misread sat on a *neighboring*
detector of the chain), which bounds what flag-local gating can do.

**Edge gate** (`--primitive edge`; fire on an isolated flag only if
its readout's |z| exceeds a threshold; the final, data-derived detector
round is never gated): a real but modest accuracy lever. At the best
2 pp-coverage-budget threshold (z ~ 1.0-1.5):

| d | p | wrong (z=0 -> gated) | coverage cost | at f_hard=0.6 |
|---|---|---|---|---|
| 3 | 1e-3 | 1423 -> 1263 (-11%) | -0.40 pp | 1423 -> 1335 (-6%) |
| 5 | 1e-3 | 371 -> 330 (-11%) | -0.96 pp | 371 -> 348 (-6%) |
| 5 | 5e-4 | 54 -> 47 (-13%) | -0.32 pp | 54 -> 51 (-6%) |
| 7 | 1e-3 | 34 -> 32 at z=1.0 (statistics thin) | -1.8 pp | 34 -> 31 |

**Bulk space-like gate** (`--primitive bulk`; fire only if BOTH flags'
readouts look confident) is the strongest accuracy lever found -- and a
cautionary tale:

| d | p | wrong (z=0 -> z=0.5) | coverage cost | at f_hard=0.6 |
|---|---|---|---|---|
| 3 | 1e-3 | 1444 -> 1486 (**worse**, and 2x-3x worse at higher z) | none (100% coverage) | worse still |
| 5 | 5e-4 | 54 -> 39 (**-28%**) | -0.05 pp | 54 -> 46 (-15%) |
| 5 | 1e-3 | 360 -> 253 (**-30%**) | -0.11 pp | 360 -> 314 (-13%) |
| 7 | 1e-3 | 34 -> 23 (-32%) | -0.31 pp | 34 -> 31 (-9%) |

At d = 3 every blocked bulk pair falls through to the edge primitive
(every ancilla is an edge ancilla), which "resolves" it with a wrong
correction: coverage stays 100% and accuracy *degrades*. At d >= 5
blocked suspicious pairs mostly leave residuals and are forwarded, so a
gentle gate (z = 0.5, i.e. only near-threshold flags blocked) removes
~30% of wrong windows at ~0.1 pp coverage -- degrading gracefully to
~13% at f_hard = 0.6.

**Part A conclusion.** Yes, misreads are deeply involved in Pinball's
wrong windows (31-62%, growing with d), and confidence can meaningfully
reduce them: the bulk gate alone removes ~30% of wrong windows at d >= 5
for ~0.1 pp of coverage at f_hard = 0 (optimistic model), and still ~13%
at f_hard = 0.6 -- the benefit shrinks roughly linearly in (1 - f_hard)
and would hit zero only at f_hard = 1. The edge gate is weaker (~11%,
~6% at f_hard = 0.6) because most wrong edge firings consume flags whose
own readout was fine. Two caveats: none of this touches the ~40-60% of
wrong windows with no misread involved, and at d = 3 gating actively
backfires. Phase 1's conclusion stands in refined form: accuracy was
never Pinball's weakness (wrong windows are at the 1e-5 level by d = 7),
so these gates are secondary to Part B.

## Part B: soft rescue for coverage

Stage R (derivation in [docs/rescue_patterns.md](docs/rescue_patterns.md),
implementation `src/predecoders_rescue.py`): after the standard pass,
residual flag pairs matching one of the five P-plus-misread shapes
(R1-R5) are resolved with P's correction when the hypothesized misread
readout's confidence exceeds `rescue_threshold` (both of them, for R3's
two-misread pattern). One extra pipeline stage, one pass, conflict-free
(flags in more than one candidate match stay active). The moved flag
must be observed -- an unconfirmed single-flag rescue would false-fire
on ~40% of leftover flags at threshold 0.01. `rescue_threshold = 1.0`
reproduces upstream bit for bit (pytest).

Grid: d in {5, 7, 9, 11, 15} x p in {5e-4, 1e-3, 2e-3} x f_hard in
{0, 0.3, 0.6} x 10 thresholds; shots 500 k / 500 k / 300 k / 200 k /
100 k by distance (runtimes 9-60 s per point -- the one-standard-pass +
cheap-residual-replay structure makes the sweep inexpensive).

**Coverage gained at the safe threshold t = 0.001** (wrong-window counts
in parentheses; "true" = share of rescues whose hypothesized misread was
real per ground truth):

| d | p | upstream cov | f_hard=0 | f_hard=0.3 | f_hard=0.6 | bandwidth (f_hard=0) |
|---|---|---|---|---|---|---|
| 5 | 1e-3 | 97.57% | +0.32 pp (197->201, 95%) | +0.22 pp | +0.13 pp | 41x -> 47x |
| 7 | 1e-3 | 92.43% | +1.42 pp (10->11, 95%) | +1.00 pp | +0.62 pp | 13.2x -> 16.2x |
| 9 | 1e-3 | 83.50% | +3.46 pp (0->0, 95%) | +2.46 pp | +1.55 pp | 6.1x -> 7.7x |
| 11 | 1e-3 | 70.76% | +6.10 pp (0->0, 95%) | +4.34 pp | +2.79 pp | 3.4x -> 4.3x |
| 15 | 1e-3 | 39.25% | **+10.67 pp** (0->0, 95%) | +7.28 pp | **+4.62 pp** | 1.6x -> 2.0x |
| 9 | 2e-3 | 51.35% | +7.74 pp (3->6, 91%) | +5.87 pp | +4.23 pp | 2.1x -> 2.4x |
| 11 | 2e-3 | 27.92% | +9.24 pp (0->0, 91%) | +6.85 pp | +4.94 pp | 1.4x -> 1.6x |
| 15 | 2e-3 | 3.30% | +4.25 pp (0->0, 91%) | +2.93 pp | +1.97 pp | 1.0x -> 1.1x |

(Full tables incl. p = 5e-4 and all thresholds in
`artifacts/rescue/*.json`; plots
`artifacts/plots/rescue_coverage_vs_wrong.png`,
`rescue_gain_vs_d.png`.)

The gain *grows* with d and p -- it is largest exactly where Pinball is
weakest, because an O(1) fraction of forwarded windows at large d are a
clean primitive pattern broken by one misread. At d = 15, p = 1e-3 the
rescue recovers 10.7 pp of coverage (39.3% -> 49.9%) and lifts the
bandwidth reduction from 1.6x to 2.0x at f_hard = 0; still +4.6 pp and
1.9x at f_hard = 0.6.

Three honesty notes:

1. **Threshold 0 (no confidence at all) gives even bigger coverage
   gains** (+13.8 pp at d = 15, p = 1e-3), because the two-flag
   residual shape is already highly specific. But its ~24% false-rescue
   fraction visibly damages accuracy where that can be measured
   (d = 7, p = 1e-3: wrong 10 -> 17; d = 9, p = 2e-3: 3 -> 9). The
   confidence veto's real job is *safety*: at t = 0.001 the false
   fraction drops to ~5% and wrong-window counts stay statistically
   unchanged, at the cost of ~20-30% of the coverage gain. A hard
   (confidence-free) stage R is a tempting simplification that this
   data does not support at the accuracy-relevant distances.
2. At p = 2e-3 and d <= 7 (dense residuals, Pinball already failing),
   rescue at any threshold worsened the wrong count beyond our
   significance cap; the safe choice there is no rescue.
3. At d = 15, p = 2e-3 upstream coverage is 3.3% -- Pinball is not
   useful there with or without rescue.

**End-to-end LER** (`experiments/ler_rescue.py`, paired samples,
t = 0.005, 1 M shots per point except 8 M at d = 7, p = 5e-4):

| d | p | f_hard | Pinball+MWPM | Rescue+MWPM | MWPM-only | coverage |
|---|---|---|---|---|---|---|
| 3 | 5e-4 | 0 | 9.32e-4 (932) | 9.32e-4 (932) | 7.58e-4 | 100% -> 100% |
| 3 | 1e-3 | 0 | 3.46e-3 (3462) | 3.46e-3 (3462) | 2.88e-3 | 100% -> 100% |
| 5 | 5e-4 | 0 | 1.08e-4 (108) | 1.08e-4 (108) | 8.2e-5 | 99.37 -> 99.45% |
| 5 | 1e-3 | 0 | 7.78e-4 (778) | 7.78e-4 (778) | 6.33e-4 | 97.62 -> 97.92% |
| 7 | 5e-4 | 0 | 8.63e-6 (69) | 8.50e-6 (68) | 8.38e-6 | 97.96 -> 98.35% |
| 7 | 1e-3 | 0 | 1.21e-4 (121) | 1.20e-4 (120) | 1.15e-4 | 92.42 -> 93.80% |
| 7 | 5e-4 | 0.6 | 6.13e-6 (49) | 6.13e-6 (49) | 5.75e-6 | 97.96 -> 98.10% |
| 7 | 1e-3 | 0.6 | 1.27e-4 (127) | 1.29e-4 (129) | 1.19e-4 | 92.43 -> 92.99% |

The acceptance criterion holds: **rescue never worsens LER** (identical
or paired-within-noise error counts at every point and both f_hard
values; the worst case is +2 errors on 127 at d = 7, p = 1e-3,
f_hard = 0.6). At d = 3 the rescue is a no-op (coverage is already
100%); the coverage benefit appears from d = 5 up and grows from there.

**Part B conclusion.** Soft rescue is the right way around to use
readout confidence in Pinball. At the safe threshold it recovers
coverage exactly where Pinball loses it -- +1.4 pp at d = 7 up to
**+10.7 pp at d = 15** (p = 1e-3, f_hard = 0), lifting the worst-case
bandwidth reduction from 1.6x to 2.0x -- at zero measurable LER cost.
The gain survives pessimistic soft information at reduced size:
**+4.6 pp at d = 15 under f_hard = 0.6** (the confidence-free t = 0
variant gains even more coverage but measurably hurts accuracy where
that is testable, so confidence is the safety mechanism, not the
engine). Hardware cost: one extra pipeline stage reusing the existing
neighbor links, plus one |z|-threshold comparator per readout.

## Part C: calibrated readout model

Source: Ali et al., *Reducing the error rate of a superconducting
logical qubit using analog readout information*, arXiv:2403.00706,
Phys. Rev. Applied 22, 044031 (2024) -- Surface-13, 17-transmon device
(QuTech/Riverlane). What it provides, and what it cannot:

- average single-shot readout assignment error **eps_RO = 1.2%**
  (their Appendix A; multiplexed: 1.6%);
- the readout PDFs are fitted as two/three-Gaussian mixtures (their
  Fig. 2c, Appendix E.1) but **no numeric means/sigma/SNR are
  published**, so the Gaussian separation must be derived from eps_RO
  (approximation, as anticipated by the task);
- **no quantitative SNR-limited vs T1-limited split** is reported, so
  f_hard = 0.5 is used as the stated placeholder. A physics estimate
  supports that order: 420 ns readout integration against average
  T1 = 23 us gives a ~0.9% chance a |1> decays during the first half of
  the window, i.e. ~0.4-0.5 of eps_RO is relaxation-limited.

Calibrated model: f_hard_cal = 0.5, eps_snr = eps_RO x 0.5 = 0.6%,
mu_cal = -Phi^-1(0.006) = 2.512 -- slightly *less* discriminating than
the invented model's mu (2.576 at p = 1e-3), with half the misreads
additionally carrying no signal. The Stim measurement channel stays at
SI1000's 5p: the hardware experiment is a d = 3 device whose physical
rates sit far above our simulated regime, and rescaling the circuit to
eps_RO = 1.2% would change the decoding problem itself; Part C imports
the *quality of the analog signal*, not the device's error rate (the
mismatch is documented in `experiments/calibrated_rerun.py`).

Rerun of the Part B flagship point, d = 7, p = 1e-3 (2 M shots,
rescue t = 0.001; `artifacts/calibrated/`):

| variant | coverage | wrong windows | bandwidth | rescues/window (true) |
|---|---|---|---|---|
| upstream Pinball | 92.42% | 35 | 13.2x | -- |
| rescue, invented model (f_hard = 0) | 93.85% (+1.43 pp) | 43 | 16.3x | 0.0150 (95.5%) |
| **rescue, calibrated** | **93.21% (+0.79 pp)** | 39 | **14.7x** | 0.0084 (90.2%) |
| edge gate z = 1.0, invented | 90.63% | 31 | 10.7x | -- |
| edge gate z = 1.0, calibrated | 90.65% | 35 | 10.7x | -- |

And the d = 5, p = 1e-3 point (rescue t = 0.005): upstream 742 wrong,
97.61% coverage; calibrated rescue +0.15 pp coverage, wrong 747
(unchanged within noise); edge gate: wrong 700 (invented) vs 696
(calibrated), both at ~1 pp coverage cost.

**Part C conclusion.** The rescue's coverage gain survives calibration
at roughly **55% of the invented-model value** (+0.79 pp vs +1.43 pp at
d = 7, p = 1e-3), with rescues still 90% true and no significant
accuracy change (35 -> 39 wrong out of 2 M is ~1 sigma). Extrapolating
that ratio to the d = 15 headline suggests ~+6 pp of real coverage --
between the f_hard = 0.3 and 0.6 rows of the Part B table, as expected
since the calibrated model is essentially (mu ~ invented, f_hard = 0.5).
The Part A edge gate, by contrast, loses its (already small) accuracy
benefit at d = 7 under calibration and is not worth its coverage cost;
the d = 5 edge-gate benefit (-6%) does survive. The main unknown
remains f_hard: it is a placeholder, and the published record simply
does not pin it down -- any hardware deployment should measure the
SNR/T1 split first.

## Phase-2 conclusions

**A.** Misreads ARE deeply involved in Pinball's wrong windows -- 31%
at d = 5, p = 2e-4 rising to ~62% at d = 7, p = 1e-3 -- but through the
space-like/edge primitives, not the time-like primitive phase 1
studied. Confidence can remove a meaningful slice of them: the bulk
space-like gate cuts wrong windows ~30% at d >= 5 for ~0.1 pp of
coverage at f_hard = 0, degrading to ~13% at f_hard = 0.6, and
*backfiring* at d = 3 where blocked pairs fall through to the edge
primitive. Still, wrong windows are at the 1e-5 level by d = 7, so this
is polish, not need: accuracy remains the thing Pinball already does
well.

**B.** The productive use of confidence is the reverse one: rescuing
forwarded windows. One extra conflict-free stage matching the five
derived P-plus-misread residual shapes, vetoed by readout confidence,
recovers coverage that grows exactly where Pinball collapses: +1.4 pp
(d = 7) to **+10.7 pp (d = 15)** at p = 1e-3 under the optimistic model,
**+4.6 pp at f_hard = 0.6**, bandwidth 1.6x -> 2.0x, with end-to-end
LER unchanged at every measurable point. The confidence veto is the
safety mechanism (t = 0 rescues more but measurably mis-corrects);
the coverage engine is the pattern shape itself.

**C.** Under a model calibrated to the only published numbers available
(Ali et al.: eps_RO = 1.2%; f_hard = 0.5 as a stated placeholder backed
by a T1 estimate), the rescue keeps ~55% of its optimistic coverage
gain (+0.79 pp of the +1.43 pp at d = 7, p = 1e-3; extrapolated ~+6 pp
at d = 15) with rescues still 90% true and no accuracy change. The
Part B conclusion survives calibration; the edge gate largely does not.
The decisive unmeasured quantity is the SNR-limited vs decay-limited
split of real readout error.

## Phase-2 compute and commands

Total phase-2 simulation time ~172 min of the 4 h budget (96 CPUs, 95
workers): Part A census 35 min, edge/bulk gate sweeps 55 min each,
rescue sweep 5 min, rescue LER 17 min, calibrated reruns 4 min. Nothing
was dropped or shrunk; per-point shots and runtimes are recorded in
every JSON under `artifacts/`.

```bash
conda run -n pinball python -m pytest tests/              # 16 passed
cd experiments
conda run -n pinball python3 wrong_window_census.py        # Part A
conda run -n pinball python3 edge_gate_sweep.py --primitive edge
conda run -n pinball python3 edge_gate_sweep.py --primitive bulk
conda run -n pinball python3 rescue_coverage.py            # Part B sweep
conda run -n pinball python3 ler_rescue.py -d 3 5 -e 0.0005 0.001 -n 1000000 -t 0.005 --f_hard 0.0   # + d 7 runs, + f_hard 0.6 (see log)
conda run -n pinball python3 calibrated_rerun.py -d 7 -e 0.001 --rescue-t 0.001 --edge-z 1.0 -n 2000000   # Part C (+ d 5)
conda run -n pinball python3 make_plots_phase2.py
```

<!-- PHASE3:BEGIN -->

# Phase 3 (branch `unknown-stage`)

_All phase-3 experiments complete; generated 2026-12-03 15:39 PST by `summarize_phase3.py`._

Design: [docs/unknown_stage.md](docs/unknown_stage.md). Predictions and decision rules, fixed before launch: [docs/phase3_preregistration.md](docs/phase3_preregistration.md). All stage-R/U numbers use the synthetic soft-readout model unless marked calibrated (D5); f_hard = 0 is the optimistic extreme. Interpretation against the pre-registered rules is added by hand after all experiments finish.

## Assessment (hand-written 2026-12-03, after all of D1-D5 finished)

**Status.** All five experiments ran to their full shot targets. D3 ran 30 M shots in 1.37 h and D4 ran 2 M runs in 0.54 h, so neither hit its time cap. No step failed. **No conclusion below depends on a pending experiment.** The pre-registered best-U selection found **no** configuration that met the d = 7 safety constraint. D3-D5 therefore used the pre-registered fallback: u = 0.01, k_max = 2, use_R, tiebreak none.

**Labels.** `[syn f=x]` marks a number from the synthetic soft-readout model at f_hard = x. These numbers are optimistic. `[cal]` marks a number from the D5 calibrated model (mu = 2.512, f_hard = 0.5). Even that model's f_hard is a placeholder. Census and oracle numbers use ground truth and do not depend on confidence.

**Q1. What is forwarded at d = 15, p = 1e-3, and what is the ceiling?**
- Upstream forwards 60.3% of windows, matching phase 2's 60.75%.
- The largest window class is `multi_cluster` (38.7%, predicted >= 30%).
- After that come collision 14.5%, `other` 14.2%, and single_P_plus_misread 11.0%.
- Data-only chains are 9.0% and multi-misread or misread-multi patterns are 12.5%.
- At cluster level, `other` (23.2%) is entirely one misread plus one data error. The pre-registration guessed this residual was mostly a flag consumed by the edge primitive, but the split is 15.7% non-R shape and 7.5% edge-consumed, so that guess was wrong.
- **Oracle ceiling.** Un-flip only the true misreads, k <= 3, require the correct logical class:
  - This recovers 20.7% of forwarded windows, which is a coverage ceiling of **52.0%** against upstream's 39.7%.
  - The pre-registered prediction was 30-55%, so the ceiling is lower than predicted.
  - Removing the locality restriction or un-flipping every misread adds at most 0.1 pp.
  - k <= 1 alone reaches 17.2% of forwarded windows.
- **The misread route is nearly exhausted.** About 79% of forwarded windows at d = 15 contain no misread pattern that P1-P5 can absorb. These are mostly multi-cluster windows, collisions and data chains. R(0.001) alone already reaches 50.0% `[syn f=0]`, which closes 84% of the gap to the ceiling. At `[syn f=0.6]` R reaches 44.0%, closing 37% of the gap.

**Q2. Does stage U recover substantially more than R, safely?** Pre-registered verdict: **"more coverage, not safely."**
- **Coverage gain over R** at d = 15, p = 1e-3 (selected U vs R(0.001); both differences far above the resolution floor):

  | f_hard | U | R | gain | vs the 52.0% ceiling |
  |---|---|---|---|---|
  | 0 `[syn]` | 56.3% | 50.0% | +6.3 pp | above |
  | 0.3 `[syn]` | 53.1% | 46.7% | +6.4 pp | above |
  | 0.6 `[syn]` | 50.0% | 44.0% | +6.0 pp | 2.0 pp below |

  The two coverage conditions of the decision rule hold (>= 2 pp, and >= 25% of R's own gain).
- **The gain is not misread recovery.**
  - A misread-recovery method cannot exceed the oracle ceiling, yet U does at f_hard = 0 and 0.3.
  - Only 32-37% of U's applied unknown sets match the true misread set `[syn]`. For R the match rate is 90%.
  - The loosest grid point (u = 0.001, k = 3) reaches 64.5% `[syn f=0]`, 12.5 pp above the ceiling, with a true-set match rate of 16%.
  - U mostly finds false but locally consistent explanations. Their correctness depends on whether the implied timelike flips land in the right logical class.
- **The safety condition fails, and is resolved.**
  - At d = 7, p = 1e-3, f_hard = 0.6, pooled over 5.5 M shots, upstream makes 99 wrong windows.
  - R adds 11 new wrong windows. The selected U adds 1,201 (98 + 1,103).
  - The best of all 72 U configs is the strictest: u = 0.3, k = 1, no R. It still adds 38 new wrong windows, which is +38% over upstream and more than R's 11. It also covers less than R does: 92.8% vs 93.1%.
  - So no U threshold in the grid meets the safety constraint or even matches R's safety.
- **Zero-wrong counts at d >= 9 are not evidence of safety.** D2 found zero new wrong windows at d >= 9, but on only 100-300 k shots. The 95% upper bounds there are 1e-5 to 3e-5. D3 below is the real test.
- **R itself at d = 7.** With 5 M shots R(0.001) makes a small number of new wrong windows that is resolved from zero: 11 against upstream's 99, a rate of about 2e-6 per window `[syn f=0.6]`. Phase 2's statement that LER is unchanged at d <= 7 should be read as holding only at phase 2's sample sizes.
- **Other predictions.**
  - Tiebreak "confidence" changes nothing: there were 0 ambiguous windows.
  - At u = 0.01, k = 1 gives 78% of the k = 3 gain over R, and k = 3 adds 0.2 pp over k = 2. At u = 0.001, k = 3 adds 1.7-2.6 pp, so "k = 3 adds < 1 pp" holds only at the selected u.
  - Search cost is mean 4-11 candidates per searched window (the median was not recorded). The maximum is 1,654 subsets at k = 2, under the 2^12 limit.

**Q3. Safety at d = 11 and continuous operation.**
- **D3** (d = 11, p = 1e-3, 30 M shots, `[syn f=0.6]`):
  - Upstream makes 2 wrong windows, a rate of 6.7e-8.
  - **R adds 0.** Its 95% upper bound is **1.0e-7** per window, 300x tighter than phase 2's 3e-5. This meets the 3e-6 criterion and the 1e-7 stretch goal.
  - **U adds 21**, a rate of 7.0e-7 with 95% upper bound 1.0e-6. That technically passes the pre-registered 3e-6 criterion. But it is a resolved nonzero excess, about 10x upstream's own wrong count, against a predicted 0-3.
  - Only 31.6% of U's applied sets were the true misreads.
  - Bottom line: R inherits Pinball's self-protection at d = 11, and U does not.
- **D4** (d = 7, p = 1e-3, W = 5, `[syn f=0.6]`): continuous operation changed the picture substantially.
  - **Spliced frame (the specified carry-forward).** Every predecoder is much worse than continuous MWPM-only (8.9e-5): upstream 3.2e-4 (3.6x), R 3.3e-4 (3.8x), U 1.19e-3 (13.4x).
  - The excess comes from windowing, not from R or U. 98% of upstream's errors occur in runs that mix resolved and forwarded windows, as pre-registered.
  - **Raw-history fallback.** Upstream and R return to 1.04x MWPM-only. The cost is that the fallback ships the full history unless all five windows resolve, which happens in only 38-39% of runs. In the isolated evaluation, 92-93% of windows resolve.
  - **U fails the survival test under both evaluations.** Spliced: 11,864 errors vs upstream's 3,184. Raw fallback: 1,744 vs 919. Both differences are resolved. U is already 2.6x worse than upstream in the isolated evaluation.
  - **R vs upstream** is +4.7% spliced and +0.4% under raw fallback. The saved JSON has no paired discordant count, so the resolution floor cannot be applied exactly. The spliced difference would be unresolved only if almost every error run were discordant.
- **D5** (calibrated, `[cal]`):
  - U keeps 78% (d = 11) and 76% (d = 15) of its `[syn f=0]` coverage gain over upstream, above the predicted 40-70%.
  - That gain includes the false-explanation coverage: U_cal reaches 52.4% at d = 15, above the 52.2% ceiling.
  - At d = 11, U_cal makes 3 new wrong windows in 2 M shots. The Poisson 95% interval excludes zero, so the prediction "unresolved from zero" fails at d = 11. At d = 15 it makes 0 in 1 M.
  - R_cal adds no new wrong windows at either distance.

**Bottom line.**
- At d = 15, p = 1e-3, a misread-aware method can gain at most about 12 pp of coverage, from 39.7% to 52.0%. R already captures most of that at f_hard = 0 `[syn]`.
- Stage U's extra +6 pp comes mainly from accepting false explanations. U measurably creates wrong windows at d = 7 (every config tested) and at d = 11 (selected config; 21 in 30 M). Under continuous operation it is the worst variant.
- R(0.001) holds a 1e-7 bound at d = 11 `[syn f=0.6]`.
- Continuous operation with a spliced frame is a problem for every predecoder, upstream included. It needs a design fix, such as a raw-history fallback or overlapping windows, before any predecoder coverage figure translates into an LER-neutral bandwidth saving.

## D1. What is in the forwarded windows (`experiments/forwarded_census.py`)

Window-level label = lowest-order ground-truth explanation of the residual (definitions in `src/forwarded_census.py`). Fractions are of forwarded windows.

| d | p | shots | upstream cov | fwd | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | multi_cluster | capped (>8) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 300,000 | 95.37% | 4.6% | 16.3% | 25.5% | 15.8% | 0.9% | 3.4% | 9.0% | 27.0% | 2.2% | 0.00% |
| 11 | 0.0005 | 200,000 | 91.38% | 8.6% | 17.3% | 24.2% | 14.7% | 0.8% | 3.7% | 9.6% | 25.2% | 4.4% | 0.00% |
| 15 | 0.0005 | 100,000 | 78.38% | 21.6% | 17.6% | 22.0% | 12.6% | 0.7% | 3.6% | 9.0% | 23.3% | 11.3% | 0.00% |
| 9 | 0.001 | 300,000 | 83.46% | 16.5% | 14.2% | 22.1% | 13.9% | 1.5% | 6.0% | 10.9% | 23.4% | 8.0% | 0.00% |
| 11 | 0.001 | 200,000 | 70.64% | 29.4% | 14.4% | 20.3% | 11.4% | 1.3% | 5.8% | 10.8% | 20.6% | 15.4% | 0.00% |
| 15 | 0.001 | 100,000 | 39.73% | 60.3% | 11.0% | 14.5% | 8.1% | 0.9% | 4.5% | 8.0% | 14.2% | 38.7% | 0.28% |

Cluster-level classes (fraction of residual clusters) and the split of `other`:

| d | p | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | other: M1D1 1-flag (edge ate partner) | other: M1D1 non-R |
|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 16.7% | 26.2% | 16.1% | 0.9% | 3.4% | 9.2% | 27.5% | 14.5% | 13.0% |
| 11 | 0.0005 | 18.1% | 25.2% | 15.5% | 0.9% | 3.9% | 10.0% | 26.3% | 11.1% | 15.3% |
| 15 | 0.0005 | 19.7% | 24.8% | 14.0% | 0.8% | 4.0% | 10.2% | 26.5% | 8.4% | 18.1% |
| 9 | 0.001 | 15.4% | 24.0% | 15.1% | 1.6% | 6.4% | 11.9% | 25.5% | 13.7% | 11.8% |
| 11 | 0.001 | 16.8% | 24.0% | 13.5% | 1.6% | 6.8% | 12.8% | 24.4% | 10.7% | 13.7% |
| 15 | 0.001 | 17.9% | 23.4% | 13.3% | 1.5% | 7.3% | 13.4% | 23.2% | 7.5% | 15.7% |

**Oracle ceiling** (un-flip only TRUE misreads; recoverable AND in the correct logical class). Restricted = stage U's candidate region + weight cap (perfect-confidence ceiling of stage U). Fractions of forwarded windows; the coverage ceiling is upstream coverage plus those windows.

| d | p | restricted k<=1 | k<=2 | k<=3 | unrestricted k<=3 | un-flip all misreads | coverage ceiling (restricted k<=3) | size-0 decompositions |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 25.8% | 26.5% | 26.5% | 26.6% | 26.5% | 96.60% | 0 |
| 11 | 0.0005 | 26.8% | 27.6% | 27.7% | 27.7% | 27.6% | 93.76% | 0 |
| 15 | 0.0005 | 26.0% | 27.5% | 27.6% | 27.7% | 27.5% | 84.35% | 0 |
| 9 | 0.001 | 23.9% | 25.3% | 25.4% | 25.6% | 25.3% | 87.66% | 0 |
| 11 | 0.001 | 23.3% | 25.4% | 25.6% | 25.7% | 25.5% | 78.16% | 0 |
| 15 | 0.001 | 17.2% | 20.3% | 20.7% | 20.8% | 20.7% | 52.22% | 0 |

![census](artifacts/phase3/plots/d1_census.png)

## D2. Stage U sweep (`experiments/unknown_sweep.py`)

Synthetic confidence model (optimistic; read every row with its f_hard). Paired samples: upstream, R and U see identical windows, so `new wrong` = n_wrong(variant) - n_wrong(upstream) is exactly the wrong windows the variant created. Oracle ceiling = restricted k<=3, same samples.

**Selected best U** (pre-registered rule, `artifacts/phase3/best_u.json`): u = 0.01, k_max = 2, use_R = True, tiebreak = none -- source: fallback (no config met the d=7 safety constraint).

| d | p | f_hard | shots | upstream cov (wrong) | R(0.001) cov (new wrong) | selected U cov (new wrong, true%) | max-cov U with new wrong <= R's | oracle ceiling | U share of oracle gap |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.0 | 500,000 | 97.96% (1) | 98.34% (0) | 98.55% (11, 53%) | 98.39% [u=0.3 k=2 R=1 none] | 98.46% | 118% |
| 9 | 0.0005 | 0.0 | 300,000 | 95.35% (0) | 96.41% (0) | 96.82% (0, 50%) | 97.17% [u=0.001 k=2 R=1 none] | 96.62% | 116% |
| 11 | 0.0005 | 0.0 | 200,000 | 91.39% (0) | 93.47% (0) | 94.15% (0, 47%) | 94.82% [u=0.001 k=3 R=0 none] | 93.79% | 115% |
| 15 | 0.0005 | 0.0 | 100,000 | 78.31% (0) | 83.67% (0) | 85.24% (0, 47%) | 86.84% [u=0.001 k=3 R=1 none] | 84.36% | 115% |
| 7 | 0.0005 | 0.3 | 500,000 | 97.96% (1) | 98.23% (0) | 98.44% (2, 55%) | 98.39% [u=0.03 k=3 R=1 none] | 98.46% | 97% |
| 9 | 0.0005 | 0.3 | 300,000 | 95.35% (0) | 96.07% (0) | 96.54% (0, 53%) | 96.93% [u=0.001 k=3 R=0 none] | 96.62% | 93% |
| 11 | 0.0005 | 0.3 | 200,000 | 91.39% (0) | 92.80% (0) | 93.61% (0, 53%) | 94.34% [u=0.001 k=3 R=1 none] | 93.79% | 92% |
| 15 | 0.0005 | 0.3 | 100,000 | 78.31% (0) | 81.94% (0) | 83.84% (0, 51%) | 85.55% [u=0.001 k=3 R=1 none] | 84.36% | 91% |
| 7 | 0.0005 | 0.6 | 500,000 | 97.96% (1) | 98.11% (0) | 98.30% (9, 48%) | 98.15% [u=0.3 k=2 R=1 none] | 98.46% | 69% |
| 9 | 0.0005 | 0.6 | 300,000 | 95.35% (0) | 95.77% (0) | 96.19% (0, 47%) | 96.61% [u=0.001 k=3 R=0 none] | 96.62% | 66% |
| 11 | 0.0005 | 0.6 | 200,000 | 91.39% (0) | 92.25% (0) | 93.02% (0, 49%) | 93.79% [u=0.001 k=3 R=1 none] | 93.79% | 68% |
| 15 | 0.0005 | 0.6 | 100,000 | 78.31% (0) | 80.40% (0) | 82.25% (0, 47%) | 84.13% [u=0.001 k=3 R=1 none] | 84.36% | 65% |
| 7 | 0.001 | 0.0 | 500,000 | 92.45% (10) | 93.87% (1) | 94.98% (117, 40%) | -- | 94.30% | 136% |
| 9 | 0.001 | 0.0 | 300,000 | 83.53% (0) | 86.98% (0) | 89.15% (5, 37%) | 87.37% [u=0.3 k=3 R=1 none] | 87.75% | 133% |
| 11 | 0.001 | 0.0 | 200,000 | 70.69% (0) | 76.92% (0) | 80.46% (1, 37%) | 83.83% [u=0.001 k=2 R=0 none] | 78.11% | 132% |
| 15 | 0.001 | 0.0 | 100,000 | 39.25% (0) | 49.97% (0) | 56.26% (0, 35%) | 64.47% [u=0.001 k=3 R=1 none] | 51.98% | 134% |
| 7 | 0.001 | 0.3 | 500,000 | 92.45% (10) | 93.45% (0) | 94.63% (112, 39%) | -- | 94.30% | 117% |
| 9 | 0.001 | 0.3 | 300,000 | 83.53% (0) | 85.99% (0) | 88.31% (2, 38%) | 88.34% [u=0.003 k=1 R=0 none] | 87.75% | 113% |
| 11 | 0.001 | 0.3 | 200,000 | 70.69% (0) | 75.04% (0) | 78.92% (0, 37%) | 82.79% [u=0.001 k=2 R=1 none] | 78.11% | 111% |
| 15 | 0.001 | 0.3 | 100,000 | 39.25% (0) | 46.72% (0) | 53.12% (0, 37%) | 61.55% [u=0.001 k=3 R=1 none] | 51.98% | 109% |
| 7 | 0.001 | 0.6 | 500,000 | 92.45% (10) | 93.09% (0) | 94.18% (98, 32%) | -- | 94.30% | 93% |
| 9 | 0.001 | 0.6 | 300,000 | 83.53% (0) | 85.12% (0) | 87.31% (3, 33%) | 85.51% [u=0.3 k=3 R=1 none] | 87.75% | 90% |
| 11 | 0.001 | 0.6 | 200,000 | 70.69% (0) | 73.52% (0) | 77.22% (0, 30%) | 82.02% [u=0.001 k=3 R=1 none] | 78.11% | 88% |
| 15 | 0.001 | 0.6 | 100,000 | 39.25% (0) | 43.99% (0) | 49.99% (0, 32%) | 58.80% [u=0.001 k=3 R=1 none] | 51.98% | 84% |

Ablation at d = 15, p = 1e-3 (coverage %, new wrong in parentheses), u = 0.001 and u = 0.01:

| f_hard | u | use_R | k=1 none | k=2 none | k=3 none | k=2 confidence | ambiguous fwd (k=2) | mean candidates | mean / max brute cost (k=2) |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 | 0.001 | False | 55.03 (0) | 61.40 (0) | 64.01 (0) | 61.40 (0) | 0 | 11.3 | 84 / 1654 |
| 0.0 | 0.001 | True | 57.91 (0) | 62.67 (0) | 64.47 (0) | 62.67 (0) | 0 | 9.9 | 68 / 1379 |
| 0.0 | 0.01 | False | 51.74 (0) | 55.09 (0) | 55.90 (0) | 55.09 (0) | 0 | 5.4 | 23 / 562 |
| 0.0 | 0.01 | True | 54.35 (0) | 56.26 (0) | 56.65 (0) | 56.26 (0) | 0 | 4.6 | 18 / 407 |
| 0.3 | 0.001 | False | 53.45 (0) | 58.95 (0) | 61.21 (0) | 58.95 (0) | 0 | 10.8 | 79 / 1276 |
| 0.3 | 0.001 | True | 55.37 (0) | 59.79 (0) | 61.55 (0) | 59.79 (0) | 0 | 9.9 | 68 / 1276 |
| 0.3 | 0.01 | False | 49.67 (0) | 52.04 (0) | 52.61 (0) | 52.04 (0) | 0 | 4.9 | 20 / 379 |
| 0.3 | 0.01 | True | 51.60 (0) | 53.12 (0) | 53.44 (0) | 53.12 (0) | 0 | 4.4 | 17 / 277 |
| 0.6 | 0.001 | False | 51.84 (0) | 56.67 (0) | 58.62 (0) | 56.67 (0) | 0 | 10.4 | 74 / 1177 |
| 0.6 | 0.001 | True | 53.04 (0) | 57.12 (0) | 58.80 (0) | 57.12 (0) | 0 | 9.8 | 67 / 1541 |
| 0.6 | 0.01 | False | 47.32 (0) | 48.94 (0) | 49.27 (0) | 48.94 (0) | 0 | 4.5 | 17 / 326 |
| 0.6 | 0.01 | True | 48.82 (0) | 49.99 (0) | 50.22 (0) | 49.99 (0) | 0 | 4.2 | 16 / 326 |

D2x (d = 7, 5 M-shot safety supplement), new wrong windows vs upstream for R(0.001) and the selected U:

| p | f_hard | shots | upstream wrong | R new wrong | selected-U new wrong | selected-U coverage |
|---|---|---|---|---|---|---|
| 0.0005 | 0.0 | 5,000,000 | 10 | 0 | 85 | 98.57% |
| 0.0005 | 0.3 | 5,000,000 | 10 | 1 | 69 | 98.45% |
| 0.0005 | 0.6 | 5,000,000 | 10 | 0 | 66 | 98.32% |
| 0.001 | 0.0 | 5,000,000 | 89 | 9 | 1148 | 94.97% |
| 0.001 | 0.3 | 5,000,000 | 89 | 11 | 1079 | 94.57% |
| 0.001 | 0.6 | 5,000,000 | 89 | 11 | 1103 | 94.16% |

![coverage](artifacts/phase3/plots/d2_coverage_vs_d.png)

## D3. Safety at scale (`experiments/safety_at_scale.py`)

d = 11, p = 0.001, f_hard = 0.6, **30,000,000 shots** (1.37 h, shot target reached). U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| variant | coverage | wrong | new wrong vs upstream | 95% upper bound on new-wrong rate |
|---|---|---|---|---|
| upstream | 70.688% | 2 | -- | 2.43e-07 (total) |
| R | 73.477% | 2 | 0 | 9.99e-08 |
| U | 77.160% | 23 | 21 | 1.01e-06 |

U detail: {'applied': 1104652, 'true_frac': 0.31603527626800115, 'size_hist': [0, 922186, 182466, 0], 'capped': 130, 'max_brute_cost': 379}; R detail: {'rescues': 1142889, 'true_frac': 0.8996569220632975}.

## D4. Continuous operation (`experiments/continuous_ler.py`, `src/sliding_windows.py`)

d = 7, p = 0.001, W = 5, f_hard = 0.6: 2,000,000 continuous runs and 10,000,000 isolated windows. Per-logical-window LER (error counts in parentheses). *Spliced frame* = the specified carry-forward (resolved windows' corrections in the frame, MWPM on forwarded windows only); *raw fallback* = MWPM on the whole raw history if anything is forwarded.

| decoder | isolated | continuous, spliced frame | continuous, raw fallback | errors in mixed runs | coverage iso / cont |
|---|---|---|---|---|---|
| MWPM only | 1.19e-04 (1191) | 8.85e-05 (885) | same | -- | -- |
| upstream + MWPM | 1.24e-04 (1241) | 3.19e-04 (3184) | 9.19e-05 (919) | 3109 | 92.42% / 73.71% |
| R + MWPM | 1.25e-04 (1249) | 3.34e-04 (3335) | 9.23e-05 (923) | 3254 | 93.07% / 74.17% |
| U + MWPM | 3.26e-04 (3258) | 1.19e-03 (11864) | 1.74e-04 (1744) | 10921 | 94.15% / 76.13% |

![continuous](artifacts/phase3/plots/d4_continuous.png)

## D5. Calibrated readout model (`experiments/calibrated_unknown.py`)

Calibrated: mu = 2.512, f_hard = 0.5 (Ali et al.; f_hard is a placeholder). Same samples decoded with the invented model at f_hard = 0 and 0.6. U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| d | shots | upstream | R_cal | U_cal | R_inv_fh0 | U_inv_fh0 | R_inv_fh0.6 | U_inv_fh0.6 | oracle ceiling | U gain retained (cal / inv f_hard=0) |
|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 2,000,000 | 70.62% (0) | 74.02% (0) | 78.29% (3) | 76.79% (0) | 80.42% (3) | 73.44% (0) | 77.12% (1) | 78.02% | 78% |
| 15 | 1,000,000 | 39.53% (0) | 45.28% (0) | 52.39% (0) | 50.22% (0) | 56.37% (0) | 44.21% (0) | 50.27% (0) | 52.19% | 76% |

(cells: coverage (new wrong vs upstream; upstream cell shows its own wrong count))


<!-- PHASE3:END -->

# Phase 4 assessment (hand-written 2026-12-07, after E0-E5 finished)

This section sits outside the PHASE4 markers so summarize_phase4.py cannot overwrite it. Every number below was checked against the JSON in `artifacts/phase4/` (the auto-generated section below regenerates byte-identical from them). All six experiments completed (rc = 0); E3 was stopped by its 1.5 h cap at 19,280,000 of 20,000,000 planned shots (96%) and is treated as complete. Nothing else is partial or pending.

## Validation gate

- **(a) PASS.** With perfect readout, the m2d pipeline's detectors and observable equal Stim's detector sampler seed for seed: 1,000,000 / 1,000,000 identical shots at both d = 7 and d = 11.
- **(b) SPLIT - FAIL at d = 11.** T1 = inf, D0 hard bits vs the phase-2 DEM pipeline (two-sample, pre-registered criterion |z| < 3):

  | d | shots/side | DEM coverage | trace T1=inf D0 coverage | diff | z | wrong windows | verdict |
  |---|---|---|---|---|---|---|---|
  | 7 | 1,000,000 | 92.390 +- 0.027% | 92.309 +- 0.027% | -0.081 pp | -2.18 | 20 vs 20 (z = 0) | PASS |
  | 11 | 300,000 | 70.646 +- 0.083% | 70.231 +- 0.084% | -0.415 pp | -3.52 | 0 vs 0 (z = 0) | **FAIL** |

- **Diagnosis (from existing data only; nothing re-run).** The trace pipeline's measured misread rate is 0.51249% (d = 11) / 0.51235% (d = 7) against the 0.5000% calibration target - a +2.5% relative excess that is ~27 sigma on the ~2.3e8 measurements behind the d = 11 number, and also visible in E0's T1 = inf Monte Carlo (err 0.512% / 0.513% vs the analytic 0.500%). A slightly-high misread rate forwards more windows, and the deficit grows with d exactly as seen (-0.08 pp at d = 7, -0.42 pp at d = 11). Wrong-window rates agree at both d. So the failure looks like a small calibration bias of the sampled trace library against its analytic target, not a structural decode error - but that is a diagnosis, not a demonstration.
- **Consequence - label policy.** Per the gate, numbers downstream of the pipeline are **UNVALIDATED PIPELINE** in the following specific sense: absolute coverage levels, and any comparison of a `[trace ...]` number against a `[syn ...]` (phase 1-3) or DEM number, carry an unquantified bias of order -0.4 pp at d = 11 (larger at d = 15). Comparisons *within* the trace pipeline - discriminator vs discriminator, R vs its own upstream, HR vs R, device vs SI1000 - are paired on identical true measurement records (same stim seeds across T1, discriminators, and predecoders), so the bias cancels to first order; those are the numbers the Q1-Q4 answers rest on.

## Answers to Q1-Q4 (vs docs/phase4_predictions.md)

Q1-Q4 are quoted from the phase-4 task brief; phase4.md itself was never committed to the repo (the wording below is recovered verbatim from the launch-session transcript).

### Q1. f_hard as an output of the physics, as a function of T1/T_RO

`[trace, E0, p = 1e-3, gu = 0]` Effective f_hard (misreads with conf <= 0.001) and the decay-limited share of misreads (D0 column; T_RO = 420 ns):

| T1 (us) | T1/T_RO | decay share of misreads | f_hard D0 | D1 | D2 | D3K8 |
|---|---|---|---|---|---|---|
| 20 | 48 | 0.99 | 0.756 | 0.775 | 0.038 | 0.000 |
| 50 | 119 | 0.40 | 0.225 | 0.257 | 0.034 | 0.012 |
| 100 | 238 | 0.20 | 0.111 | 0.129 | 0.033 | 0.032 |
| 200 | 476 | 0.10 | 0.060 | 0.071 | 0.032 | 0.040 |
| inf | - | 0.00 | 0.008 | 0.009 | 0.009 | 0.009 |

- For boxcar integration (D0), f_hard is a real, large output of the physics: phase 1-3's invented knob values (0.3-0.6) correspond to T1/T_RO between ~50 and ~120. **P1 confirmed** on every D0 point (0.756 vs ~0.75 predicted at T1 = 20; 0.225 vs 0.23; 0.111 vs 0.10-0.15; 0.060 vs 0.05-0.08; 0.008 vs 0.01). Decay share 0.399 at T1 = 50, p = 1e-3 (predicted 0.36-0.42); at p = 5e-4 it is 0.800, a hair above the predicted 0.71-0.79. The QEC-context X-ancilla decay share matches E0 within 0.01 (0.40 vs 0.40 at T1 = 50) `[trace T1=50, E2]`, and the fresh-frame control drops it to 0.09 (predicted 0.04-0.10).
- For trace-aware discriminators, f_hard is nearly flat in T1 at 0.01-0.04 (D2) - decay stops producing *confident* misreads. **P2 confirmed**: D0 0.225/0.545 (p = 1e-3 / 5e-4, predicted 0.20-0.26 / 0.48-0.58), D2 0.034/0.084 (0.02-0.07 / 0.04-0.10), D3K8 0.012/0.028 (0.01-0.06 / 0.03-0.08; the 0.028 is marginally below range). The structural bound (calibrated confidence implies f_hard <= ~0.2 at p = 1e-3) holds: D0 violates it (0.225), D2/D3K8 respect it, exactly as predicted.
- **P7 confirmed**: turning on thermal excitation (Gamma_up = 1/(5 ms), 1/(1 ms)) moves misread rate, decay share and f_hard by < 0.012 each `[trace T1=50, E0 gu points]`.

### Q2. Misread-rate and f_hard reduction vs boxcar, and the price

`[trace, E0, p = 1e-3]`
- **Raw misread rate (Q2a):** D2 cuts it vs D0 by 8.9% at T1 = 50 us (0.452% vs 0.496%; predicted ~10%) and by 41% at T1 = 20 us (0.301% vs 0.513%; predicted ~45%). D1 (matched filter) cuts 4.4% at T1 = 50; D3K8 only 3.0% at T1 = 50 but 37% at T1 = 20. On the device library D2 cuts 7.4% (1.106% vs 1.194%) `[device, E0]`.
- **Effective f_hard (Q2b):** D0 0.225 -> D2 0.034 (6.6x) -> D3K8 0.012 (19x) at T1 = 50 us; at T1 = 20 us, D0 0.756 -> D3K8 0.000.
- **The price of calibration (predicted, confirmed):** the veto's pass rate on *correct* readouts rises from 0.067 (D0) to 0.286 (D2) and 0.487 (D3K8) at T1 = 50, p = 1e-3 (predicted ~0.07 / ~0.29 / ~0.45). An honest confidence cannot rule out an early decay, so a calibrated discriminator is necessarily more permissive - this is what later shows up as non-misread rescues and the 2 new wrong windows in E3.
- **Heralds:** in QEC context at d = 11, T1 = 50 `[trace T1=50, E2]`, herald precision for "this readout is misread" is 0.17 (D2) and 0.26 (D3K8) - under P4's predicted 0.3 - with transition precision 0.48/0.47 and recall-on-decay-misreads 0.10/0.00 (E0): the herald fires mostly on late, correctly-read decays, as predicted.

### Q3. How much of stage R's coverage gain does that recover, with wrong windows unchanged?

Best trace discriminator per the pre-registered rule (highest R(0.001) coverage at d = 11, p = 1e-3, T1 = 50, safety side-condition met, no 0.1-pp tie): **D3K8** (77.47% vs D2's 76.94%; new wrong 0 for both).

`[trace, E2, p = 1e-3, T1 = 50]` R's gain over D0-upstream on identical shots:

| d | gain D0 | gain D3K8 (best) | gain D0 at T1=inf | recovery (D3K8) | misread-oracle ceiling (D0) |
|---|---|---|---|---|---|
| 7 | +0.71 pp | +1.57 pp | +1.00 pp | 2.98 | - |
| 11 | +3.06 pp | +6.67 pp | +4.24 pp | 3.05 | - |
| 15 | +5.05 pp | +11.64 pp | +7.10 pp | 3.21 | 48.33% |

- D0-upstream coverage at d = 15 is 39.59% (predicted 39.7 +- 1.5, same as phase 3's DEM value) - but see the validation gate: the absolute level is UNVALIDATED PIPELINE; the gains are paired.
- **P3 outcome: ranges for D0 confirmed, best-trace gain exceeds the prediction.** Predicted best gain +5 to +9 pp at d = 15, T1 = 50; measured +10.39 (D2) and +11.64 (D3K8). The pre-registered recovery fraction (gain_best - gain_D0)/(gain_D0,inf - gain_D0) is **3.2** - not merely >= 0.5 ("possibly above 1"): the trace discriminator does not just recover the decay-limited loss, it beats the T1 = inf D0 baseline, because it both removes ~9% of misreads upstream and passes 7x more correct readouts through the veto. At T1 = 20, D2's *upstream alone* beats D0 upstream by +6.1 pp at d = 11 (predicted >= 2 pp).
- **Against the oracle ceiling** (upstream coverage if an oracle un-flipped up to 3 *true misreads* per forwarded window, correct class only): at d = 15, T1 = 50, R+D0 (44.64%) sits 3.7 pp below the D0 ceiling (48.33%), while R+D3K8 (51.24%) *exceeds* its own ceiling (48.76%). That is not a contradiction: the ceiling bounds misread-driven rescue only, and with the permissive calibrated veto ~37% of D3K8-R's rescues fire on residuals not caused by a true misread (rescue true fraction 0.629 vs 0.880 for D0-R) yet still resolve the window. The same mechanism is why safety needed E3.
- **"Wrong windows unchanged" holds at d >= 11 but not exactly at d = 7:** at d = 11 and 15 (100k-300k shots) every configuration has 0 wrong windows; at d = 7 (1M shots) D2-R/D3K8-R add 5-6 wrong windows vs their own upstream at T1 = 20-50 (e.g. 12 -> 18), where D0-R adds 0. See E3 for the at-scale answer.
- **Rescue true fraction:** D0-R 0.880 (predicted ~0.85); D2-R 0.696, D3K8-R 0.629 (predicted 0.65-0.80; D3K8 marginally below).

**Safety at scale (E3, d = 11, p = 1e-3, T1 = 50, 19.28M shots - cap-stopped at 96% of plan):** new wrong windows vs own upstream: D0-R 0, D1-R 0, D2-R 2, D3K8-R 2 (predicted D0 0-2, trace 0-5). The 2-count excess is 2-vs-0 discordant pairs (rate 1.0e-7/shot, 95% upper bound 3.8e-7/shot) - **not a resolved excess** under the pre-registered rule (McNemar p ~ 0.5). Upstream-with-D2-hard-bits makes no more wrong windows than D0 upstream (1 vs 1). HR adds nothing beyond R. **P5 confirmed.**

**Headline decision rule: SUPPORTED at T1 = 50 us (and at 20 and 100 us), p = 1e-3, d = 15.** The best trace discriminator's R gain exceeds D0's by +6.59 pp (resolved; paired McNemar z ~ 90 on the underlying coverages), which is 321% >= 50% of the D0 decay loss (2.05 pp), and E3 shows no resolved new-wrong-window excess. At p = 5e-4 the recovery formula degenerates at T1 = 20 (the infeasible-calibration point has *more* rescue headroom than T1 = inf, so the denominator flips sign); at T1 = 50-100 recovery is 1.9-2.3. All of this is within-pipeline and unaffected by the validation caveat to first order.

**P4 (HeraldRescue) confirmed - HR does NOT beat R.** HR - R = +0.00 pp at every d = 15 point (and <= +0.02 pp everywhere else); in E3 HR's counts equal R's exactly. The predicted mechanism (herald fires on late decays D2 already reads correctly; confidence already flags the ambiguous early ones) matches the measured herald recall-on-decay-misreads of 0.10/0.00. The herald is not worth its wire.

### Q4. Cost per sample and data rates (E5, analytic - input to the SFQ argument, not a costing)

- **D3K8 (cusum), the best QEC performer, is nearly free:** 1 add/sample, 1.39 amortized ops/sample, 243 state bits/qubit, latency 110 samples vs boxcar's 106. The exact HMM path-sum (D2) costs ~107 MACs/sample and 2889 state bits - about 80x D3K8 - for *less* coverage at d = 15 (and its 2-state approximation D2f still needs 16 ops/sample). The accuracy ranking and the cost ranking are inverted, which is the practical headline.
- **Raw traces cannot leave the fridge:** at 1000 qubits, raw 12-bit traces peak at 3.0 Tb/s, 1260x the 500 Mb/s syndrome rate (8-bit: 2.0 Tb/s). In-fridge discrimination with a 6-bit soft output is 3.0 Gb/s - 6x the syndrome rate. The discriminator must live next to the ADC; D3K8's budget fits that constraint, D2's does not.

### Device-calibrated point (E4) `[device]` (SI1000 circuit noise at p = 1e-3; readout 1.2%, T1 = 23 us, s/sigma = 0.250)

- Upstream D0 coverage falls to 85.48% at d = 7 and 51.95% at d = 11, i.e. -6.96 pp and -18.85 pp vs the SI1000 T1 = 50 point. **P6's direction confirmed, magnitude under-predicted ~2x** (predicted -3 / -10 pp).
- The best trace discriminator recovers +2.46 pp of upstream coverage at d = 11 (D2, 54.41%; predicted 1-3 pp) and R's gain is much larger than at the SI1000 point (+13.24 pp D2-R at d = 11 vs +6.14 pp at T1 = 50), as predicted - more misreads, more to rescue.
- **Safety caveat at small d:** on the device library at d = 7 (1M shots), D2-R adds 23 and D3K8-R adds 24 new wrong windows vs their own upstreams (D0-R adds 8, D1-R 3); at d = 11, 300k shots, all zero. With device-grade (1.2%) readout the permissive veto's wrong-rescue cost is no longer negligible at small distance; a per-device re-tune of the rescue threshold t would be needed before using R below d ~ 9. This conclusion rests on one 1M-shot point and is not covered by a pre-registered prediction.

### Prediction scorecard

P1 confirmed (decay share at p = 5e-4 marginally above range). P2 confirmed (D3K8 at 5e-4 marginally below). P3: D0 ranges confirmed; best-trace gain *exceeded* the predicted range and recovery landed at ~3x, not ~1x. P4 confirmed in both outcome and mechanism. P5 confirmed. P6 direction confirmed, coverage-drop magnitude under-predicted ~2x. P7 confirmed. The one failed gate is E1(b) at d = 11 (above); no Q1-Q4 conclusion rests on a pending or failed *experiment*, but every absolute coverage level inherits the UNVALIDATED PIPELINE caveat.

<!-- PHASE4 START -->
# Phase 4 (branch `trace-readout`): time-resolved readout

**All experiments present.** Generated by summarize_phase4.py. The hand-written assessment against docs/phase4_predictions.md is in the 'Phase 4 assessment' section above (kept outside these markers).

Labels: `[trace T1=x, Dk]` trace-model results, `[device]` E4, `[syn f=x]` phase 1-3 numbers. Pre-registration: docs/phase4_predictions.md (committed before launch). Model: src/trace_readout.py, src/discriminators.py, src/measurement_pipeline.py, src/predecoders_trace.py.

## Pre-registered predictions vs measured (auto-generated)

| prediction | predicted | measured |
|---|---|---|
| P1 decay share D0, T1=50, p=1e-3 | 0.36-0.42 | 0.399 |
| P1 decay share D0, T1=50, p=5e-4 | 0.71-0.79 | 0.800 |
| P2 f_hard D0, T1=50, p=1e-3 / 5e-4 | 0.20-0.26 / 0.48-0.58 | 0.225 / 0.545 |
| P2 f_hard D2, T1=50, p=1e-3 / 5e-4 | 0.02-0.07 / 0.04-0.10 | 0.034 / 0.084 |
| P2 f_hard D3K8, T1=50, p=1e-3 / 5e-4 | 0.01-0.06 / 0.03-0.08 | 0.012 / 0.028 |
| P3 D0 upstream coverage d=15 p=1e-3 T1=50 | 39.7 +- 1.5 | 39.59% |
| P3 R gain D0, T1=50 | +3.5 to +6.5 pp | +5.05 pp |
| P3 R gain best trace (D1/D2/D3K8), T1=50 | +5 to +9 pp | +5.50 / +10.39 / +11.64 pp |
| P4 HR - R coverage (D2, D3K8), d=15 T1=50 | < 0.3 pp | +0.00 / +0.00 pp |
| P3 R gain D0, T1=inf | +4.5 to +8.5 pp | +7.10 pp |
| P5 new wrong windows (R / HR) at d=11, E3 | D0-R 0-2; trace R 0-5 | D0 0/0; D1 0/0; D2 2/2; D3K8 2/2 |

## E0. Discriminator characterization

Calibration (boxcar, threshold 0, state-averaged error = 5p unless infeasible):

| point | T1/T_RO | s/sigma | feasible | P(err\|0) | P(err\|1) | decay floor | library vs direct max\|z\| |
|---|---|---|---|---|---|---|---|
| device | 55 | 0.250 | True | 0.777% | 1.623% | 0.430% | 1.80 |
| p=0.0005_T1=100_gu=0 | 238 | 0.306 | True | 0.151% | 0.349% | 0.099% | 1.69 |
| p=0.0005_T1=200_gu=0 | 476 | 0.297 | True | 0.201% | 0.299% | 0.050% | 1.30 |
| p=0.0005_T1=20_gu=0 | 48 | 0.290 | False | 0.250% | 1.233% | 0.494% | 2.16 |
| p=0.0005_T1=50_gu=0 | 119 | 0.339 | True | 0.052% | 0.448% | 0.198% | 2.59 |
| p=0.0005_T1=None_gu=0 | inf | 0.290 | True | 0.250% | 0.250% | 0.000% | 2.10 |
| p=0.001_T1=100_gu=0 | 238 | 0.274 | True | 0.402% | 0.598% | 0.099% | 2.17 |
| p=0.001_T1=200_gu=0 | 476 | 0.270 | True | 0.451% | 0.549% | 0.050% | 2.01 |
| p=0.001_T1=20_gu=0 | 48 | 0.396 | True | 0.006% | 0.994% | 0.494% | 1.37 |
| p=0.001_T1=50_gu=0.0002 | 119 | 0.284 | True | 0.305% | 0.695% | 0.200% | 1.05 |
| p=0.001_T1=50_gu=0.001 | 119 | 0.285 | True | 0.313% | 0.687% | 0.208% | 0.87 |
| p=0.001_T1=50_gu=0 | 119 | 0.283 | True | 0.303% | 0.697% | 0.198% | 1.45 |
| p=0.001_T1=None_gu=0 | inf | 0.266 | True | 0.500% | 0.500% | 0.000% | 1.01 |

Per discriminator (`[trace T1=x, Dk]`; t = 0.001; 'pass|correct' = P(conf > t | correct readout), the veto's false-pass rate):

| point | disc | err\|0 | err\|1 | misread | decay share | f_hard eff | f_hard (decay / noise) | pass\|correct | sum conf / misreads | herald prec / rec (transition) | herald rec on decay misreads |
|---|---|---|---|---|---|---|---|---|---|---|---|
| device | D0 | 0.764% | 1.623% | 1.194% | 0.36 | 0.168 | 0.45 / 0.01 | 0.155 | 0.68 | - / 0.00 | 0.00 |
| device | D0L | 0.797% | 1.591% | 1.194% | 0.36 | 0.002 | 0.00 / 0.00 | 0.588 | 1.01 | - / 0.00 | 0.00 |
| device | D1 | 0.707% | 1.588% | 1.148% | 0.39 | 0.192 | 0.48 / 0.01 | 0.144 | 0.65 | - / 0.00 | 0.00 |
| device | D2 | 0.788% | 1.424% | 1.106% | 0.34 | 0.006 | 0.01 / 0.00 | 0.526 | 1.00 | 0.59 / 0.15 | 0.04 |
| device | D2f | 0.791% | 1.423% | 1.107% | 0.34 | 0.003 | 0.00 / 0.00 | 0.574 | 1.04 | 0.58 / 0.15 | 0.03 |
| device | D3K4 | 0.821% | 1.516% | 1.169% | 0.34 | 0.002 | 0.00 / 0.00 | 0.589 | 1.01 | 0.53 / 0.12 | 0.00 |
| device | D3K8 | 0.806% | 1.471% | 1.139% | 0.34 | 0.002 | 0.00 / 0.00 | 0.590 | 1.02 | 0.55 / 0.13 | 0.00 |
| p=0.0005_T1=100_gu=0 | D0 | 0.156% | 0.343% | 0.250% | 0.39 | 0.241 | 0.60 / 0.01 | 0.035 | 0.64 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D0L | 0.156% | 0.343% | 0.250% | 0.39 | 0.061 | 0.15 / 0.01 | 0.272 | 1.04 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D1 | 0.139% | 0.333% | 0.236% | 0.43 | 0.273 | 0.62 / 0.01 | 0.031 | 0.60 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D2 | 0.154% | 0.292% | 0.223% | 0.37 | 0.071 | 0.18 / 0.01 | 0.140 | 1.00 | 0.39 / 0.31 | 0.17 |
| p=0.0005_T1=100_gu=0 | D2f | 0.154% | 0.292% | 0.223% | 0.37 | 0.059 | 0.15 / 0.01 | 0.171 | 1.05 | 0.39 / 0.30 | 0.16 |
| p=0.0005_T1=100_gu=0 | D3K4 | 0.243% | 0.289% | 0.266% | 0.28 | 0.054 | 0.18 / 0.01 | 0.308 | 1.05 | 0.35 / 0.26 | 0.00 |
| p=0.0005_T1=100_gu=0 | D3K8 | 0.235% | 0.275% | 0.255% | 0.28 | 0.056 | 0.18 / 0.01 | 0.304 | 1.05 | 0.37 / 0.28 | 0.00 |
| p=0.0005_T1=200_gu=0 | D0 | 0.198% | 0.303% | 0.250% | 0.21 | 0.132 | 0.59 / 0.01 | 0.045 | 0.81 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D0L | 0.198% | 0.303% | 0.250% | 0.21 | 0.063 | 0.28 / 0.00 | 0.158 | 1.02 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D1 | 0.176% | 0.281% | 0.228% | 0.23 | 0.154 | 0.62 / 0.01 | 0.040 | 0.79 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D2 | 0.183% | 0.268% | 0.225% | 0.21 | 0.062 | 0.26 / 0.01 | 0.094 | 1.00 | 0.23 / 0.26 | 0.18 |
| p=0.0005_T1=200_gu=0 | D2f | 0.183% | 0.268% | 0.225% | 0.21 | 0.058 | 0.25 / 0.01 | 0.104 | 1.02 | 0.23 / 0.26 | 0.18 |
| p=0.0005_T1=200_gu=0 | D3K4 | 0.281% | 0.266% | 0.273% | 0.15 | 0.068 | 0.42 / 0.00 | 0.151 | 1.02 | 0.19 / 0.22 | 0.00 |
| p=0.0005_T1=200_gu=0 | D3K8 | 0.272% | 0.256% | 0.264% | 0.16 | 0.071 | 0.43 / 0.00 | 0.143 | 1.03 | 0.20 / 0.23 | 0.00 |
| p=0.0005_T1=20_gu=0 | D0 | 0.247% | 1.249% | 0.748% | 0.67 | 0.387 | 0.57 / 0.01 | 0.057 | 0.39 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D0L | 0.338% | 1.142% | 0.740% | 0.65 | 0.004 | 0.00 / 0.01 | 0.524 | 1.00 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D1 | 0.224% | 1.254% | 0.739% | 0.70 | 0.425 | 0.60 / 0.01 | 0.052 | 0.36 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D2 | 0.309% | 0.969% | 0.639% | 0.60 | 0.010 | 0.01 / 0.00 | 0.467 | 1.00 | 0.73 / 0.25 | 0.02 |
| p=0.0005_T1=20_gu=0 | D2f | 0.313% | 0.971% | 0.642% | 0.60 | 0.002 | 0.00 / 0.00 | 0.528 | 1.07 | 0.73 / 0.25 | 0.02 |
| p=0.0005_T1=20_gu=0 | D3K4 | 0.321% | 1.052% | 0.686% | 0.60 | 0.002 | 0.00 / 0.00 | 0.534 | 1.01 | 0.70 / 0.21 | 0.00 |
| p=0.0005_T1=20_gu=0 | D3K8 | 0.319% | 1.017% | 0.668% | 0.60 | 0.001 | 0.00 / 0.00 | 0.533 | 1.00 | 0.71 / 0.23 | 0.00 |
| p=0.0005_T1=50_gu=0 | D0 | 0.052% | 0.438% | 0.245% | 0.80 | 0.545 | 0.68 / 0.01 | 0.013 | 0.26 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D0L | 0.052% | 0.438% | 0.245% | 0.80 | 0.041 | 0.05 / 0.01 | 0.381 | 1.06 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D1 | 0.047% | 0.447% | 0.247% | 0.82 | 0.578 | 0.70 / 0.02 | 0.011 | 0.23 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D2 | 0.083% | 0.322% | 0.202% | 0.70 | 0.084 | 0.12 / 0.00 | 0.203 | 0.99 | 0.61 / 0.38 | 0.13 |
| p=0.0005_T1=50_gu=0 | D2f | 0.082% | 0.321% | 0.202% | 0.70 | 0.050 | 0.07 / 0.00 | 0.287 | 1.09 | 0.61 / 0.37 | 0.12 |
| p=0.0005_T1=50_gu=0 | D3K4 | 0.154% | 0.313% | 0.234% | 0.58 | 0.031 | 0.05 / 0.00 | 0.417 | 1.04 | 0.58 / 0.33 | 0.00 |
| p=0.0005_T1=50_gu=0 | D3K8 | 0.146% | 0.304% | 0.225% | 0.59 | 0.028 | 0.04 / 0.00 | 0.438 | 1.03 | 0.60 / 0.35 | 0.00 |
| p=0.0005_T1=None_gu=0 | D0 | 0.255% | 0.250% | 0.252% | 0.00 | 0.009 | 0.00 / 0.01 | 0.055 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D0L | 0.257% | 0.248% | 0.253% | 0.00 | 0.008 | 0.00 / 0.01 | 0.056 | 1.01 | - / - | - |
| p=0.0005_T1=None_gu=0 | D1 | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D2 | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D2f | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | 0.00 / - | - |
| p=0.0005_T1=None_gu=0 | D3K4 | 0.343% | 0.234% | 0.289% | 0.00 | 0.008 | 0.00 / 0.01 | 0.053 | 0.99 | 0.00 / - | - |
| p=0.0005_T1=None_gu=0 | D3K8 | 0.333% | 0.227% | 0.280% | 0.00 | 0.009 | 0.00 / 0.01 | 0.053 | 1.00 | 0.00 / - | - |
| p=0.001_T1=100_gu=0 | D0 | 0.407% | 0.591% | 0.499% | 0.20 | 0.111 | 0.51 / 0.01 | 0.086 | 0.82 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D0L | 0.407% | 0.591% | 0.499% | 0.20 | 0.029 | 0.13 / 0.00 | 0.328 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D1 | 0.371% | 0.560% | 0.466% | 0.22 | 0.129 | 0.54 / 0.01 | 0.079 | 0.80 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D2 | 0.389% | 0.531% | 0.460% | 0.20 | 0.033 | 0.14 / 0.01 | 0.197 | 1.00 | 0.31 / 0.21 | 0.14 |
| p=0.001_T1=100_gu=0 | D2f | 0.389% | 0.530% | 0.459% | 0.20 | 0.027 | 0.11 / 0.01 | 0.232 | 1.03 | 0.30 / 0.20 | 0.13 |
| p=0.001_T1=100_gu=0 | D3K4 | 0.488% | 0.536% | 0.512% | 0.17 | 0.027 | 0.14 / 0.00 | 0.345 | 1.02 | 0.26 / 0.17 | 0.00 |
| p=0.001_T1=100_gu=0 | D3K8 | 0.473% | 0.523% | 0.498% | 0.17 | 0.032 | 0.17 / 0.00 | 0.333 | 1.02 | 0.27 / 0.18 | 0.00 |
| p=0.001_T1=200_gu=0 | D0 | 0.458% | 0.560% | 0.509% | 0.10 | 0.060 | 0.53 / 0.01 | 0.095 | 0.90 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D0L | 0.458% | 0.560% | 0.509% | 0.10 | 0.041 | 0.34 / 0.01 | 0.168 | 1.00 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D1 | 0.412% | 0.519% | 0.465% | 0.11 | 0.071 | 0.57 / 0.01 | 0.087 | 0.90 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D2 | 0.420% | 0.508% | 0.464% | 0.10 | 0.032 | 0.25 / 0.01 | 0.145 | 1.00 | 0.17 / 0.21 | 0.15 |
| p=0.001_T1=200_gu=0 | D2f | 0.420% | 0.509% | 0.464% | 0.10 | 0.030 | 0.24 / 0.01 | 0.156 | 1.01 | 0.17 / 0.21 | 0.15 |
| p=0.001_T1=200_gu=0 | D3K4 | 0.540% | 0.522% | 0.531% | 0.08 | 0.038 | 0.40 / 0.01 | 0.177 | 0.99 | 0.13 / 0.16 | 0.00 |
| p=0.001_T1=200_gu=0 | D3K8 | 0.519% | 0.508% | 0.513% | 0.08 | 0.040 | 0.43 / 0.01 | 0.169 | 1.00 | 0.15 / 0.18 | 0.00 |
| p=0.001_T1=20_gu=0 | D0 | 0.006% | 1.020% | 0.513% | 0.99 | 0.756 | 0.77 / 0.01 | 0.003 | 0.06 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D0L | 0.054% | 0.861% | 0.457% | 0.94 | 0.008 | 0.01 / 0.00 | 0.478 | 0.99 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D1 | 0.005% | 1.052% | 0.528% | 0.99 | 0.775 | 0.78 / 0.00 | 0.002 | 0.05 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D2 | 0.067% | 0.535% | 0.301% | 0.88 | 0.038 | 0.04 / 0.00 | 0.352 | 0.99 | 0.85 / 0.51 | 0.06 |
| p=0.001_T1=20_gu=0 | D2f | 0.069% | 0.537% | 0.303% | 0.88 | 0.002 | 0.00 / 0.00 | 0.487 | 1.13 | 0.85 / 0.51 | 0.05 |
| p=0.001_T1=20_gu=0 | D3K4 | 0.125% | 0.556% | 0.341% | 0.81 | 0.004 | 0.01 / 0.00 | 0.495 | 1.00 | 0.83 / 0.46 | 0.00 |
| p=0.001_T1=20_gu=0 | D3K8 | 0.102% | 0.547% | 0.324% | 0.83 | 0.000 | 0.00 / 0.00 | 0.506 | 0.99 | 0.84 / 0.48 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D0 | 0.296% | 0.692% | 0.494% | 0.41 | 0.236 | 0.57 / 0.01 | 0.066 | 0.64 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D0L | 0.296% | 0.692% | 0.494% | 0.41 | 0.017 | 0.04 / 0.00 | 0.462 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D1 | 0.266% | 0.671% | 0.469% | 0.44 | 0.267 | 0.59 / 0.01 | 0.060 | 0.61 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D2 | 0.301% | 0.593% | 0.447% | 0.39 | 0.037 | 0.09 / 0.01 | 0.287 | 1.01 | 0.49 / 0.23 | 0.09 |
| p=0.001_T1=50_gu=0.0002 | D2f | 0.302% | 0.593% | 0.447% | 0.39 | 0.022 | 0.05 / 0.00 | 0.376 | 1.06 | 0.49 / 0.23 | 0.09 |
| p=0.001_T1=50_gu=0.0002 | D3K4 | 0.325% | 0.669% | 0.497% | 0.36 | 0.019 | 0.05 / 0.00 | 0.472 | 1.03 | 0.39 / 0.15 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D3K8 | 0.315% | 0.653% | 0.484% | 0.36 | 0.015 | 0.04 / 0.00 | 0.487 | 1.03 | 0.41 / 0.16 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D0 | 0.314% | 0.700% | 0.507% | 0.41 | 0.233 | 0.55 / 0.01 | 0.064 | 0.62 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D0L | 0.314% | 0.700% | 0.507% | 0.41 | 0.025 | 0.06 / 0.00 | 0.458 | 1.00 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D1 | 0.283% | 0.680% | 0.482% | 0.44 | 0.269 | 0.59 / 0.01 | 0.059 | 0.59 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D2 | 0.316% | 0.601% | 0.459% | 0.39 | 0.045 | 0.11 / 0.00 | 0.293 | 0.99 | 0.51 / 0.22 | 0.09 |
| p=0.001_T1=50_gu=0.001 | D2f | 0.317% | 0.600% | 0.459% | 0.39 | 0.028 | 0.06 / 0.00 | 0.383 | 1.04 | 0.50 / 0.22 | 0.08 |
| p=0.001_T1=50_gu=0.001 | D3K4 | 0.339% | 0.679% | 0.509% | 0.36 | 0.025 | 0.06 / 0.00 | 0.479 | 1.00 | 0.42 / 0.15 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D3K8 | 0.331% | 0.662% | 0.497% | 0.36 | 0.023 | 0.06 / 0.00 | 0.487 | 1.00 | 0.44 / 0.17 | 0.00 |
| p=0.001_T1=50_gu=0 | D0 | 0.304% | 0.689% | 0.496% | 0.40 | 0.225 | 0.55 / 0.01 | 0.067 | 0.65 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D0L | 0.304% | 0.689% | 0.496% | 0.40 | 0.015 | 0.03 / 0.00 | 0.454 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D1 | 0.276% | 0.672% | 0.474% | 0.43 | 0.257 | 0.59 / 0.01 | 0.061 | 0.61 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D2 | 0.310% | 0.595% | 0.452% | 0.38 | 0.034 | 0.08 / 0.01 | 0.286 | 1.00 | 0.48 / 0.23 | 0.10 |
| p=0.001_T1=50_gu=0 | D2f | 0.310% | 0.596% | 0.453% | 0.38 | 0.020 | 0.04 / 0.01 | 0.375 | 1.05 | 0.49 / 0.23 | 0.10 |
| p=0.001_T1=50_gu=0 | D3K4 | 0.381% | 0.606% | 0.493% | 0.33 | 0.014 | 0.04 / 0.00 | 0.475 | 1.03 | 0.45 / 0.20 | 0.00 |
| p=0.001_T1=50_gu=0 | D3K8 | 0.371% | 0.591% | 0.481% | 0.34 | 0.012 | 0.03 / 0.00 | 0.487 | 1.02 | 0.47 / 0.21 | 0.00 |
| p=0.001_T1=None_gu=0 | D0 | 0.512% | 0.513% | 0.513% | 0.00 | 0.008 | 0.00 / 0.01 | 0.104 | 0.98 | - / - | - |
| p=0.001_T1=None_gu=0 | D0L | 0.512% | 0.513% | 0.513% | 0.00 | 0.008 | 0.00 / 0.01 | 0.104 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D1 | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D2 | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D2f | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | 0.00 / - | - |
| p=0.001_T1=None_gu=0 | D3K4 | 0.574% | 0.477% | 0.525% | 0.00 | 0.007 | 0.00 / 0.01 | 0.105 | 1.00 | 0.00 / - | - |
| p=0.001_T1=None_gu=0 | D3K8 | 0.565% | 0.462% | 0.514% | 0.00 | 0.009 | 0.00 / 0.01 | 0.093 | 1.00 | 0.00 / - | - |

Plots: `artifacts/phase4/plots/e0_fhard_vs_T1.png`, `artifacts/phase4/plots/e0_calibration_p1e-3_T1_50.png`.

## E1. Pipeline validation

- (b) d=11, 300,000 shots: upstream coverage DEM 70.646% vs trace T1=inf D0 70.231% (z = -3.52); wrong windows 0 vs 0 (z = 0.00) -> **FAIL**. For information, R(0.001): 76.80% `[syn f=0]` vs 74.50% `[trace T1=inf, D0]`.
- (b) d=7, 1,000,000 shots: upstream coverage DEM 92.390% vs trace T1=inf D0 92.309% (z = -2.18); wrong windows 20 vs 20 (z = 0.00) -> **PASS**. For information, R(0.001): 93.83% `[syn f=0]` vs 93.29% `[trace T1=inf, D0]`.
- (a) d=11: 1,000,000 / 1,000,000 shots have identical detectors and observable -> **PASS**
- (a) d=7: 1,000,000 / 1,000,000 shots have identical detectors and observable -> **PASS**

## E2. Coverage and safety `[trace T1=x, Dk]`

| point | disc | cov up | cov R | cov HR | R gain vs D0 up (pp, McNemar z) | wrong up / R / HR | new wrong R / HR (vs own up) | rescues/window R | R true frac | HR true frac | x misread | decay share | f_hard eff | pass\|correct | oracle ceiling |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d=7 p=0.001 T1=20 (1000000 shots) | D0 | 92.11% | 92.30% | 92.30% | +0.19 (43.6) | 23 / 23 / 23 | 0 / 0 | 0.0020 | 0.982 | 0.982 | 0.512% | 0.99 | 0.755 | 0.003 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D1 | 91.96% | 92.14% | 92.14% | +0.03 (4.9) | 24 / 24 / 24 | 0 / 0 | 0.0019 | 0.984 | 0.984 | 0.528% | 0.99 | 0.775 | 0.002 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D2 | 93.96% | 94.91% | 94.91% | +2.80 (155.4) | 12 / 18 / 18 | 6 / 6 | 0.0099 | 0.584 | 0.582 | 0.301% | 0.88 | 0.038 | 0.352 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D3K8 | 93.78% | 94.97% | 94.98% | +2.87 (153.2) | 12 / 18 / 18 | 6 / 6 | 0.0125 | 0.547 | 0.546 | 0.324% | 0.83 | 0.000 | 0.506 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D0 | 92.44% | 93.15% | 93.15% | +0.71 (84.1) | 28 / 28 / 28 | 0 / 0 | 0.0075 | 0.881 | 0.881 | 0.495% | 0.40 | 0.224 | 0.067 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D1 | 92.63% | 93.27% | 93.27% | +0.83 (67.2) | 32 / 32 / 32 | 0 / 0 | 0.0068 | 0.878 | 0.878 | 0.473% | 0.43 | 0.257 | 0.061 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D2 | 92.82% | 93.94% | 93.94% | +1.49 (101.0) | 28 / 33 / 33 | 5 / 5 | 0.0118 | 0.698 | 0.698 | 0.451% | 0.38 | 0.034 | 0.286 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D3K8 | 92.59% | 94.02% | 94.02% | +1.57 (98.1) | 27 / 32 / 32 | 5 / 5 | 0.0151 | 0.628 | 0.628 | 0.480% | 0.34 | 0.012 | 0.487 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D0 | 92.40% | 93.25% | 93.25% | +0.85 (92.2) | 19 / 20 / 20 | 1 / 1 | 0.0090 | 0.869 | 0.869 | 0.500% | 0.20 | 0.111 | 0.086 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D1 | 92.69% | 93.45% | 93.45% | +1.04 (77.0) | 18 / 19 / 19 | 1 / 1 | 0.0081 | 0.872 | 0.872 | 0.467% | 0.22 | 0.129 | 0.078 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D2 | 92.74% | 93.74% | 93.74% | +1.33 (91.6) | 18 / 19 / 19 | 1 / 1 | 0.0106 | 0.763 | 0.763 | 0.462% | 0.20 | 0.033 | 0.197 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D3K8 | 92.42% | 93.68% | 93.68% | +1.27 (81.3) | 19 / 21 / 21 | 2 / 2 | 0.0134 | 0.686 | 0.686 | 0.500% | 0.17 | 0.031 | 0.333 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D0 | 92.28% | 93.28% | 93.28% | +1.00 (99.9) | 29 / 31 / 31 | 2 / 2 | 0.0106 | 0.868 | 0.868 | 0.512% | 0.00 | 0.008 | 0.104 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D1 | 92.68% | 93.58% | 93.58% | +1.29 (88.4) | 20 / 23 / 23 | 3 / 3 | 0.0095 | 0.869 | 0.869 | 0.464% | 0.00 | 0.009 | 0.095 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D2 | 92.68% | 93.58% | 93.58% | +1.29 (88.4) | 20 / 23 / 23 | 3 / 3 | 0.0095 | 0.869 | 0.869 | 0.464% | 0.00 | 0.009 | 0.095 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D3K8 | 92.25% | 93.24% | 93.24% | +0.96 (64.8) | 25 / 28 / 28 | 3 / 3 | 0.0105 | 0.883 | 0.883 | 0.514% | 0.00 | 0.009 | 0.093 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D0 | 69.57% | 70.35% | 70.35% | +0.78 (48.4) | 0 / 0 / 0 | 0 / 0 | 0.0110 | 0.985 | 0.985 | 0.512% | 0.99 | 0.756 | 0.003 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D1 | 69.14% | 69.87% | 69.87% | +0.29 (14.5) | 0 / 0 / 0 | 0 / 0 | 0.0104 | 0.985 | 0.985 | 0.528% | 0.99 | 0.776 | 0.002 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D2 | 75.69% | 80.00% | 80.01% | +10.42 (167.3) | 0 / 0 / 0 | 0 / 0 | 0.0546 | 0.588 | 0.587 | 0.301% | 0.88 | 0.039 | 0.352 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D3K8 | 75.08% | 80.47% | 80.48% | +10.90 (167.5) | 0 / 0 / 0 | 0 / 0 | 0.0682 | 0.554 | 0.554 | 0.324% | 0.83 | 0.000 | 0.506 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D0 | 70.80% | 73.86% | 73.86% | +3.06 (95.8) | 0 / 0 / 0 | 0 / 0 | 0.0415 | 0.877 | 0.877 | 0.496% | 0.40 | 0.225 | 0.067 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D1 | 71.40% | 74.18% | 74.18% | +3.39 (80.7) | 0 / 0 / 0 | 0 / 0 | 0.0378 | 0.876 | 0.876 | 0.474% | 0.43 | 0.258 | 0.061 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D2 | 72.06% | 76.94% | 76.94% | +6.14 (118.9) | 0 / 0 / 0 | 0 / 0 | 0.0643 | 0.702 | 0.702 | 0.452% | 0.38 | 0.035 | 0.286 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D3K8 | 71.29% | 77.47% | 77.47% | +6.67 (119.0) | 0 / 0 / 0 | 0 / 0 | 0.0815 | 0.631 | 0.631 | 0.480% | 0.34 | 0.012 | 0.487 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D0 | 70.87% | 74.45% | 74.45% | +3.58 (103.6) | 0 / 0 / 0 | 0 / 0 | 0.0485 | 0.868 | 0.868 | 0.499% | 0.20 | 0.111 | 0.086 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D1 | 71.81% | 75.03% | 75.03% | +4.16 (90.4) | 0 / 0 / 0 | 0 / 0 | 0.0433 | 0.866 | 0.866 | 0.466% | 0.22 | 0.129 | 0.079 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D2 | 71.95% | 76.22% | 76.22% | +5.34 (106.9) | 0 / 0 / 0 | 0 / 0 | 0.0569 | 0.759 | 0.759 | 0.460% | 0.20 | 0.033 | 0.197 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D3K8 | 70.91% | 76.26% | 76.26% | +5.38 (100.6) | 0 / 0 / 0 | 0 / 0 | 0.0712 | 0.691 | 0.691 | 0.498% | 0.17 | 0.032 | 0.333 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D0 | 70.45% | 74.69% | 74.69% | +4.24 (112.8) | 0 / 0 / 0 | 0 / 0 | 0.0574 | 0.867 | 0.867 | 0.512% | 0.00 | 0.008 | 0.104 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D1 | 71.76% | 75.58% | 75.58% | +5.13 (102.5) | 0 / 0 / 0 | 0 / 0 | 0.0510 | 0.861 | 0.861 | 0.464% | 0.00 | 0.008 | 0.095 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D2 | 71.76% | 75.58% | 75.58% | +5.13 (102.5) | 0 / 0 / 0 | 0 / 0 | 0.0510 | 0.861 | 0.861 | 0.464% | 0.00 | 0.008 | 0.095 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D3K8 | 70.49% | 74.66% | 74.66% | +4.22 (84.0) | 0 / 0 / 0 | 0 / 0 | 0.0565 | 0.876 | 0.876 | 0.513% | 0.00 | 0.008 | 0.093 | - |
| d=15 p=0.001 T1=20 (100000 shots) | D0 | 37.74% | 39.03% | 39.03% | +1.30 (36.0) | 0 / 0 / 0 | 0 / 0 | 0.0320 | 0.983 | 0.983 | 0.513% | 0.99 | 0.756 | 0.003 | 47.76% |
| d=15 p=0.001 T1=20 (100000 shots) | D1 | 37.11% | 38.29% | 38.29% | +0.56 (12.9) | 0 / 0 / 0 | 0 / 0 | 0.0302 | 0.986 | 0.986 | 0.529% | 0.99 | 0.776 | 0.002 | 47.39% |
| d=15 p=0.001 T1=20 (100000 shots) | D2 | 47.10% | 55.39% | 55.41% | +17.65 (126.8) | 0 / 0 / 0 | 0 / 0 | 0.1579 | 0.585 | 0.583 | 0.301% | 0.88 | 0.039 | 0.352 | 53.02% |
| d=15 p=0.001 T1=20 (100000 shots) | D3K8 | 46.18% | 56.36% | 56.38% | +18.63 (128.4) | 0 / 0 / 0 | 0 / 0 | 0.1943 | 0.545 | 0.545 | 0.324% | 0.83 | 0.000 | 0.506 | 52.39% |
| d=15 p=0.001 T1=50 (100000 shots) | D0 | 39.59% | 44.64% | 44.64% | +5.05 (71.0) | 0 / 0 / 0 | 0 / 0 | 0.1194 | 0.880 | 0.880 | 0.497% | 0.40 | 0.224 | 0.067 | 48.33% |
| d=15 p=0.001 T1=50 (100000 shots) | D1 | 40.48% | 45.09% | 45.09% | +5.50 (61.0) | 0 / 0 / 0 | 0 / 0 | 0.1072 | 0.877 | 0.877 | 0.474% | 0.43 | 0.257 | 0.061 | 48.86% |
| d=15 p=0.001 T1=50 (100000 shots) | D2 | 41.47% | 49.98% | 49.98% | +10.39 (91.0) | 0 / 0 / 0 | 0 / 0 | 0.1842 | 0.696 | 0.696 | 0.452% | 0.38 | 0.035 | 0.286 | 49.42% |
| d=15 p=0.001 T1=50 (100000 shots) | D3K8 | 40.42% | 51.24% | 51.24% | +11.64 (94.1) | 0 / 0 / 0 | 0 / 0 | 0.2330 | 0.629 | 0.629 | 0.481% | 0.34 | 0.012 | 0.487 | 48.76% |
| d=15 p=0.001 T1=100 (100000 shots) | D0 | 39.39% | 45.46% | 45.46% | +6.07 (77.9) | 0 / 0 / 0 | 0 / 0 | 0.1405 | 0.868 | 0.868 | 0.499% | 0.20 | 0.111 | 0.086 | 47.86% |
| d=15 p=0.001 T1=100 (100000 shots) | D1 | 40.74% | 46.39% | 46.39% | +7.00 (70.2) | 0 / 0 / 0 | 0 / 0 | 0.1265 | 0.865 | 0.865 | 0.465% | 0.22 | 0.129 | 0.079 | 48.79% |
| d=15 p=0.001 T1=100 (100000 shots) | D2 | 40.91% | 48.46% | 48.46% | +9.06 (82.9) | 0 / 0 / 0 | 0 / 0 | 0.1638 | 0.759 | 0.759 | 0.460% | 0.20 | 0.033 | 0.197 | 48.86% |
| d=15 p=0.001 T1=100 (100000 shots) | D3K8 | 39.46% | 48.71% | 48.71% | +9.32 (80.0) | 0 / 0 / 0 | 0 / 0 | 0.2040 | 0.689 | 0.689 | 0.498% | 0.17 | 0.032 | 0.333 | 47.92% |
| d=15 p=0.001 T1=inf (100000 shots) | D0 | 39.29% | 46.39% | 46.39% | +7.10 (84.3) | 0 / 0 / 0 | 0 / 0 | 0.1624 | 0.866 | 0.866 | 0.513% | 0.00 | 0.008 | 0.104 | 48.03% |
| d=15 p=0.001 T1=inf (100000 shots) | D1 | 41.09% | 47.63% | 47.63% | +8.34 (77.4) | 0 / 0 / 0 | 0 / 0 | 0.1441 | 0.862 | 0.862 | 0.464% | 0.00 | 0.009 | 0.095 | 49.15% |
| d=15 p=0.001 T1=inf (100000 shots) | D2 | 41.09% | 47.63% | 47.63% | +8.34 (77.4) | 0 / 0 / 0 | 0 / 0 | 0.1441 | 0.862 | 0.862 | 0.464% | 0.00 | 0.009 | 0.095 | 49.15% |
| d=15 p=0.001 T1=inf (100000 shots) | D3K8 | 39.16% | 46.17% | 46.17% | +6.88 (63.9) | 0 / 0 / 0 | 0 / 0 | 0.1614 | 0.877 | 0.877 | 0.514% | 0.00 | 0.009 | 0.093 | 47.97% |
| d=7 p=0.0005 T1=20 (1000000 shots) | D0 | 94.74% | 95.33% | 95.33% | +0.60 (77.3) | 6 / 7 / 7 | 1 / 1 | 0.0062 | 0.954 | 0.954 | 0.748% | 0.67 | 0.387 | 0.057 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D1 | 94.79% | 95.33% | 95.33% | +0.60 (52.6) | 5 / 6 / 6 | 1 / 1 | 0.0057 | 0.952 | 0.952 | 0.739% | 0.70 | 0.425 | 0.052 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D2 | 95.61% | 96.79% | 96.79% | +2.06 (124.6) | 2 / 3 / 3 | 1 / 1 | 0.0122 | 0.839 | 0.839 | 0.640% | 0.60 | 0.010 | 0.467 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D3K8 | 95.41% | 96.72% | 96.72% | +1.98 (119.8) | 4 / 6 / 6 | 2 / 2 | 0.0135 | 0.833 | 0.833 | 0.669% | 0.60 | 0.002 | 0.533 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D0 | 97.96% | 98.06% | 98.06% | +0.10 (31.5) | 3 / 3 / 3 | 0 / 0 | 0.0010 | 0.952 | 0.952 | 0.246% | 0.80 | 0.544 | 0.013 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D1 | 97.95% | 98.04% | 98.04% | +0.08 (16.5) | 3 / 3 / 3 | 0 / 0 | 0.0009 | 0.956 | 0.956 | 0.247% | 0.82 | 0.578 | 0.011 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D2 | 98.18% | 98.43% | 98.43% | +0.47 (59.0) | 2 / 2 / 2 | 0 / 0 | 0.0026 | 0.734 | 0.733 | 0.203% | 0.70 | 0.084 | 0.203 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D3K8 | 98.08% | 98.46% | 98.46% | +0.50 (53.9) | 2 / 2 / 2 | 0 / 0 | 0.0038 | 0.645 | 0.644 | 0.225% | 0.59 | 0.028 | 0.438 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D0 | 97.96% | 98.16% | 98.16% | +0.19 (44.0) | 1 / 1 / 1 | 0 / 0 | 0.0020 | 0.926 | 0.926 | 0.249% | 0.39 | 0.242 | 0.035 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D1 | 98.03% | 98.20% | 98.20% | +0.24 (36.4) | 1 / 1 / 1 | 0 / 0 | 0.0017 | 0.927 | 0.927 | 0.236% | 0.43 | 0.273 | 0.031 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D2 | 98.09% | 98.35% | 98.35% | +0.39 (51.3) | 1 / 1 / 1 | 0 / 0 | 0.0026 | 0.802 | 0.801 | 0.223% | 0.37 | 0.071 | 0.139 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D3K8 | 97.95% | 98.31% | 98.31% | +0.34 (39.7) | 1 / 1 / 1 | 0 / 0 | 0.0036 | 0.711 | 0.711 | 0.256% | 0.28 | 0.056 | 0.304 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D0 | 97.96% | 98.23% | 98.23% | +0.27 (52.2) | 2 / 2 / 2 | 0 / 0 | 0.0028 | 0.930 | 0.930 | 0.252% | 0.00 | 0.009 | 0.055 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D1 | 98.08% | 98.31% | 98.31% | +0.36 (45.8) | 2 / 2 / 2 | 0 / 0 | 0.0024 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D2 | 98.08% | 98.31% | 98.31% | +0.36 (45.8) | 2 / 2 / 2 | 0 / 0 | 0.0024 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D3K8 | 97.83% | 98.13% | 98.13% | +0.17 (20.1) | 2 / 2 / 2 | 0 / 0 | 0.0031 | 0.932 | 0.932 | 0.280% | 0.00 | 0.009 | 0.053 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D0 | 79.86% | 82.50% | 82.50% | +2.64 (89.0) | 0 / 0 / 0 | 0 / 0 | 0.0322 | 0.949 | 0.949 | 0.748% | 0.67 | 0.388 | 0.057 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D1 | 79.98% | 82.39% | 82.39% | +2.53 (64.5) | 0 / 0 / 0 | 0 / 0 | 0.0294 | 0.951 | 0.951 | 0.740% | 0.70 | 0.425 | 0.052 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D2 | 82.84% | 88.23% | 88.23% | +8.37 (143.2) | 0 / 0 / 0 | 0 / 0 | 0.0624 | 0.842 | 0.842 | 0.640% | 0.60 | 0.010 | 0.467 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D3K8 | 82.14% | 88.01% | 88.01% | +8.15 (139.2) | 0 / 0 / 0 | 0 / 0 | 0.0684 | 0.839 | 0.839 | 0.668% | 0.60 | 0.001 | 0.533 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D0 | 91.22% | 91.72% | 91.72% | +0.51 (39.1) | 0 / 0 / 0 | 0 / 0 | 0.0055 | 0.953 | 0.953 | 0.245% | 0.80 | 0.546 | 0.013 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D1 | 91.17% | 91.65% | 91.65% | +0.43 (24.4) | 0 / 0 / 0 | 0 / 0 | 0.0052 | 0.956 | 0.956 | 0.246% | 0.82 | 0.579 | 0.011 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D2 | 92.04% | 93.40% | 93.41% | +2.19 (71.7) | 0 / 0 / 0 | 0 / 0 | 0.0147 | 0.734 | 0.733 | 0.202% | 0.70 | 0.084 | 0.203 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D3K8 | 91.69% | 93.67% | 93.67% | +2.45 (70.0) | 0 / 0 / 0 | 0 / 0 | 0.0213 | 0.640 | 0.639 | 0.224% | 0.59 | 0.028 | 0.438 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D0 | 91.29% | 92.26% | 92.26% | +0.97 (54.0) | 0 / 0 / 0 | 0 / 0 | 0.0106 | 0.929 | 0.929 | 0.250% | 0.39 | 0.241 | 0.035 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D1 | 91.52% | 92.39% | 92.39% | +1.10 (45.5) | 0 / 0 / 0 | 0 / 0 | 0.0094 | 0.925 | 0.925 | 0.236% | 0.43 | 0.273 | 0.031 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D2 | 91.76% | 93.08% | 93.08% | +1.79 (62.8) | 0 / 0 / 0 | 0 / 0 | 0.0142 | 0.806 | 0.805 | 0.223% | 0.37 | 0.072 | 0.139 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D3K8 | 91.21% | 93.03% | 93.03% | +1.75 (53.5) | 0 / 0 / 0 | 0 / 0 | 0.0197 | 0.715 | 0.715 | 0.255% | 0.28 | 0.057 | 0.304 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D0 | 91.22% | 92.61% | 92.61% | +1.39 (64.5) | 0 / 0 / 0 | 0 / 0 | 0.0149 | 0.920 | 0.920 | 0.253% | 0.00 | 0.008 | 0.055 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D1 | 91.67% | 92.90% | 92.90% | +1.68 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0132 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D2 | 91.67% | 92.90% | 92.90% | +1.68 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0132 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D3K8 | 90.71% | 92.25% | 92.25% | +1.04 (33.5) | 0 / 0 / 0 | 0 / 0 | 0.0167 | 0.933 | 0.933 | 0.280% | 0.00 | 0.008 | 0.053 | - |
| d=15 p=0.0005 T1=20 (100000 shots) | D0 | 55.80% | 61.21% | 61.21% | +5.41 (73.6) | 0 / 0 / 0 | 0 / 0 | 0.0908 | 0.960 | 0.960 | 0.747% | 0.67 | 0.388 | 0.057 | 70.65% |
| d=15 p=0.0005 T1=20 (100000 shots) | D1 | 56.06% | 60.95% | 60.95% | +5.14 (55.4) | 0 / 0 / 0 | 0 / 0 | 0.0832 | 0.962 | 0.962 | 0.739% | 0.70 | 0.425 | 0.051 | 70.80% |
| d=15 p=0.0005 T1=20 (100000 shots) | D2 | 61.29% | 73.24% | 73.25% | +17.44 (121.5) | 0 / 0 / 0 | 0 / 0 | 0.1768 | 0.852 | 0.852 | 0.639% | 0.60 | 0.010 | 0.467 | 73.38% |
| d=15 p=0.0005 T1=20 (100000 shots) | D3K8 | 60.01% | 72.94% | 72.95% | +17.14 (119.4) | 0 / 0 / 0 | 0 / 0 | 0.1936 | 0.847 | 0.847 | 0.668% | 0.60 | 0.001 | 0.533 | 72.68% |
| d=15 p=0.0005 T1=50 (100000 shots) | D0 | 78.27% | 79.57% | 79.57% | +1.29 (36.0) | 0 / 0 / 0 | 0 / 0 | 0.0165 | 0.962 | 0.962 | 0.245% | 0.80 | 0.545 | 0.013 | 82.67% |
| d=15 p=0.0005 T1=50 (100000 shots) | D1 | 78.19% | 79.38% | 79.38% | +1.10 (23.7) | 0 / 0 / 0 | 0 / 0 | 0.0150 | 0.961 | 0.961 | 0.247% | 0.82 | 0.578 | 0.011 | 82.65% |
| d=15 p=0.0005 T1=50 (100000 shots) | D2 | 80.13% | 83.51% | 83.51% | +5.24 (65.0) | 0 / 0 / 0 | 0 / 0 | 0.0412 | 0.738 | 0.738 | 0.202% | 0.70 | 0.084 | 0.203 | 83.56% |
| d=15 p=0.0005 T1=50 (100000 shots) | D3K8 | 79.29% | 84.23% | 84.23% | +5.96 (64.2) | 0 / 0 / 0 | 0 / 0 | 0.0601 | 0.637 | 0.637 | 0.225% | 0.59 | 0.028 | 0.438 | 83.05% |
| d=15 p=0.0005 T1=100 (100000 shots) | D0 | 78.35% | 80.87% | 80.87% | +2.52 (50.2) | 0 / 0 / 0 | 0 / 0 | 0.0313 | 0.934 | 0.934 | 0.250% | 0.39 | 0.242 | 0.035 | 82.70% |
| d=15 p=0.0005 T1=100 (100000 shots) | D1 | 78.96% | 81.22% | 81.22% | +2.86 (44.2) | 0 / 0 / 0 | 0 / 0 | 0.0279 | 0.936 | 0.936 | 0.236% | 0.43 | 0.274 | 0.031 | 83.03% |
| d=15 p=0.0005 T1=100 (100000 shots) | D2 | 79.50% | 82.85% | 82.86% | +4.50 (58.9) | 0 / 0 / 0 | 0 / 0 | 0.0414 | 0.806 | 0.805 | 0.223% | 0.37 | 0.072 | 0.140 | 83.34% |
| d=15 p=0.0005 T1=100 (100000 shots) | D3K8 | 78.17% | 82.88% | 82.88% | +4.53 (52.3) | 0 / 0 / 0 | 0 / 0 | 0.0580 | 0.712 | 0.712 | 0.255% | 0.28 | 0.056 | 0.304 | 82.62% |
| d=15 p=0.0005 T1=inf (100000 shots) | D0 | 78.39% | 81.75% | 81.75% | +3.36 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0418 | 0.928 | 0.928 | 0.253% | 0.00 | 0.009 | 0.055 | 82.64% |
| d=15 p=0.0005 T1=inf (100000 shots) | D1 | 79.30% | 82.27% | 82.27% | +3.89 (51.3) | 0 / 0 / 0 | 0 / 0 | 0.0367 | 0.926 | 0.926 | 0.228% | 0.00 | 0.009 | 0.050 | 83.10% |
| d=15 p=0.0005 T1=inf (100000 shots) | D2 | 79.30% | 82.27% | 82.27% | +3.89 (51.3) | 0 / 0 / 0 | 0 / 0 | 0.0367 | 0.926 | 0.926 | 0.228% | 0.00 | 0.009 | 0.050 | 83.10% |
| d=15 p=0.0005 T1=inf (100000 shots) | D3K8 | 77.19% | 80.91% | 80.91% | +2.52 (31.3) | 0 / 0 / 0 | 0 / 0 | 0.0467 | 0.938 | 0.938 | 0.280% | 0.00 | 0.009 | 0.053 | 81.96% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D0 | 72.98% | 75.86% | 75.86% | +2.88 (92.9) | 0 / 0 / 0 | 0 / 0 | 0.0382 | 0.867 | 0.867 | 0.333% | 0.09 | 0.058 | 0.066 | 77.26% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D1 | 73.63% | 76.25% | 76.25% | +3.27 (79.0) | 0 / 0 / 0 | 0 / 0 | 0.0347 | 0.869 | 0.869 | 0.307% | 0.10 | 0.069 | 0.060 | 77.66% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D2 | 73.56% | 77.78% | 77.78% | +4.80 (98.5) | 0 / 0 / 0 | 0 / 0 | 0.0554 | 0.666 | 0.666 | 0.332% | 0.08 | 0.015 | 0.475 | 77.58% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D3K8 | 72.45% | 77.95% | 77.95% | +4.97 (93.6) | 0 / 0 / 0 | 0 / 0 | 0.0724 | 0.577 | 0.577 | 0.388% | 0.06 | 0.006 | 0.829 | 76.90% |

Recovery of stage R's decay-limited gain (gain = R coverage minus D0-upstream coverage on the same shots; recovery = (gain_k - gain_D0) / (gain_D0,T1=inf - gain_D0)):

| d | p | T1 | gain D0 | gain D1 | gain D2 | gain D3K8 | gain D0 at T1=inf | recovery D1 / D2 / D3K8 |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.001 | 20 | +0.19 | +0.03 | +2.80 | +2.87 | +1.00 | -0.20 / 3.23 / 3.31 |
| 7 | 0.001 | 50 | +0.71 | +0.83 | +1.49 | +1.57 | +1.00 | 0.41 / 2.71 / 2.98 |
| 7 | 0.001 | 100 | +0.85 | +1.04 | +1.33 | +1.27 | +1.00 | 1.30 / 3.24 / 2.83 |
| 11 | 0.001 | 20 | +0.78 | +0.29 | +10.42 | +10.90 | +4.24 | -0.14 / 2.79 / 2.92 |
| 11 | 0.001 | 50 | +3.06 | +3.39 | +6.14 | +6.67 | +4.24 | 0.28 / 2.61 / 3.05 |
| 11 | 0.001 | 100 | +3.58 | +4.16 | +5.34 | +5.38 | +4.24 | 0.88 / 2.66 / 2.72 |
| 15 | 0.001 | 20 | +1.30 | +0.56 | +17.65 | +18.63 | +7.10 | -0.13 / 2.82 / 2.99 |
| 15 | 0.001 | 50 | +5.05 | +5.50 | +10.39 | +11.64 | +7.10 | 0.22 / 2.60 / 3.21 |
| 15 | 0.001 | 100 | +6.07 | +7.00 | +9.06 | +9.32 | +7.10 | 0.91 / 2.90 / 3.15 |
| 7 | 0.0005 | 20 | +0.60 | +0.60 | +2.06 | +1.98 | +0.27 | 0.00 / -4.50 / -4.26 |
| 7 | 0.0005 | 50 | +0.10 | +0.08 | +0.47 | +0.50 | +0.27 | -0.13 / 2.16 / 2.31 |
| 7 | 0.0005 | 100 | +0.19 | +0.24 | +0.39 | +0.34 | +0.27 | 0.53 / 2.43 / 1.89 |
| 11 | 0.0005 | 20 | +2.64 | +2.53 | +8.37 | +8.15 | +1.39 | 0.09 / -4.56 / -4.39 |
| 11 | 0.0005 | 50 | +0.51 | +0.43 | +2.19 | +2.45 | +1.39 | -0.09 / 1.91 / 2.21 |
| 11 | 0.0005 | 100 | +0.97 | +1.10 | +1.79 | +1.75 | +1.39 | 0.31 / 1.98 / 1.87 |
| 15 | 0.0005 | 20 | +5.41 | +5.14 | +17.44 | +17.14 | +3.36 | 0.13 / -5.87 / -5.73 |
| 15 | 0.0005 | 50 | +1.29 | +1.10 | +5.24 | +5.96 | +3.36 | -0.09 / 1.91 / 2.26 |
| 15 | 0.0005 | 100 | +2.52 | +2.86 | +4.50 | +4.53 | +3.36 | 0.41 / 2.35 / 2.39 |

Plot: `artifacts/phase4/plots/e2_coverage_vs_T1.png`.

## E3. Safety at scale (d = 11, p = 1e-3, T1 = 50 us)

d=11_p=0.001_T1=50.json: 19,280,000 shots, 1.53 h (stopped by the 1.5 h cap)

| disc | predecoder | coverage | wrong | new wrong vs own up (rate, 95% upper) | lost wrong | new wrong vs D0 up | rescue true frac |
|---|---|---|---|---|---|---|---|
| D0 | up | 70.658% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D0 | R | 73.696% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.879 |
| D0 | HR | 73.696% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.879 |
| D1 | up | 71.243% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D1 | R | 74.008% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.878 |
| D1 | HR | 74.008% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.878 |
| D2 | up | 71.861% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D2 | R | 76.719% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.699 |
| D2 | HR | 76.721% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.699 |
| D3K8 | up | 71.132% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D3K8 | R | 77.300% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.630 |
| D3K8 | HR | 77.300% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.630 |

## E4. Device-calibrated readout `[device]` (circuit noise SI1000 at p = 1e-3; readout 1.2% at T1 = 23 us)

| point | disc | cov up | cov R | cov HR | R gain vs D0 up (pp, McNemar z) | wrong up / R / HR | new wrong R / HR (vs own up) | rescues/window R | R true frac | HR true frac | x misread | decay share | f_hard eff | pass\|correct | oracle ceiling |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| [device] d=11 (300000 shots) | D0 | 51.95% | 59.23% | 59.23% | +7.27 (147.7) | 0 / 0 / 0 | 0 / 0 | 0.1266 | 0.898 | 0.898 | 1.194% | 0.36 | 0.168 | 0.155 | - |
| [device] d=11 (300000 shots) | D1 | 53.14% | 59.93% | 59.93% | +7.97 (124.2) | 0 / 0 / 0 | 0 / 0 | 0.1169 | 0.895 | 0.895 | 1.148% | 0.39 | 0.191 | 0.144 | - |
| [device] d=11 (300000 shots) | D2 | 54.41% | 65.20% | 65.20% | +13.24 (174.7) | 0 / 0 / 0 | 0 / 0 | 0.1760 | 0.794 | 0.794 | 1.107% | 0.34 | 0.006 | 0.526 | - |
| [device] d=11 (300000 shots) | D3K8 | 53.54% | 64.93% | 64.93% | +12.98 (171.9) | 0 / 0 / 0 | 0 / 0 | 0.1866 | 0.787 | 0.787 | 1.139% | 0.34 | 0.002 | 0.590 | - |
| [device] d=7 (1000000 shots) | D0 | 85.48% | 87.68% | 87.68% | +2.20 (148.3) | 66 / 74 / 74 | 8 / 8 | 0.0246 | 0.893 | 0.893 | 1.193% | 0.36 | 0.168 | 0.155 | - |
| [device] d=7 (1000000 shots) | D1 | 85.96% | 87.98% | 87.98% | +2.50 (116.9) | 53 / 56 / 56 | 3 / 3 | 0.0226 | 0.895 | 0.895 | 1.148% | 0.39 | 0.191 | 0.144 | - |
| [device] d=7 (1000000 shots) | D2 | 86.46% | 89.59% | 89.59% | +4.11 (167.2) | 53 / 76 / 76 | 23 / 23 | 0.0347 | 0.788 | 0.788 | 1.106% | 0.34 | 0.006 | 0.526 | - |
| [device] d=7 (1000000 shots) | D3K8 | 86.10% | 89.44% | 89.44% | +3.96 (162.5) | 55 / 79 / 79 | 24 / 24 | 0.0370 | 0.781 | 0.781 | 1.139% | 0.34 | 0.002 | 0.590 | - |

## E5. Hardware cost (analytic)

| discriminator | adds/sample | MACs/sample | LUT/sample | amortized ops/sample | state bits (b=12) | latency (samples) | end of window |
|---|---|---|---|---|---|---|---|
| D0 boxcar | 1 | 0 | 0 | 1.02 | 19 | 106 | 1 compare (sign), 1 LUT or multiply (confidence) |
| D1 matched | 0 | 1 | 0 | 1.02 | 27 | 106 | 1 compare, 1 LUT or multiply |
| D2 hmm (exact path-sum) | 0 | 107 | 0 | 109.06 | 2889 | 113 | 107 LUT exp + 107 adds (log-sum-exp), 2 compares |
| D2f hmm2 (2-state fwd-bwd) | 4 | 8 | 4 | 16.02 | 1324 | 211 | normalize, 1 compare; herald needs 2 more running sums |
| D3 cusum K=4 | 1 | 0 | 0 | 1.20 | 135 | 109 | 4 mult + 4 add at sub-window ends; 3 shift+sub+compare, 1 compare vs H, 2 sign checks, 1 LUT |
| D3 cusum K=8 | 1 | 0 | 0 | 1.39 | 243 | 110 | 8 mult + 8 add at sub-window ends; 7 shift+sub+compare, 1 compare vs H, 2 sign checks, 1 LUT |

| qubits | syndrome rate | raw traces, peak, 8 bit | raw, peak, 12 bit | raw (ancillas, cycle avg, 12 bit) / syndrome | soft output (6 b/readout) |
|---|---|---|---|---|---|
| 1000 | 500.00 Mb/s | 2.00 Tb/s | 3.00 Tb/s | 1260x | 3.00 Gb/s |
| 10000 | 5.00 Gb/s | 20.00 Tb/s | 30.00 Tb/s | 1260x | 30.00 Gb/s |


<!-- PHASE4 END -->
