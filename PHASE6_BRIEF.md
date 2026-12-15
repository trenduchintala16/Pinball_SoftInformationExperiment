# Phase 6 brief: is soft readout information a big lever for predecoding?

**Short answer: no.** We swept readout noise from mild to 20x the gate error
across three code distances, gave an idealized soft-information rescue stage
every advantage we could justify, and tried soft priors inside a BP decoder
on two codes. Nowhere did soft information turn a predecoder from "forwards
too much" into "forwards little." Pre-registered verdicts (committed before
the runs, docs/phase6_predictions.md): **H-A = minor everywhere** (predicted
"moderate"), **H-B = weak** (predicted "moderate on the BB code").

## Test A — when readout noise dominates, how much can soft info recover?

SI1000 circuit noise, gate error p, readout flip = eta*p (eta = 5 is stock).
"Oracle" = fraction of forwarded windows a perfect misread-fixer could
resolve; "R gain" = realistic rescue stage (half the misreads invisible,
false-alarm rate 3%). All soft numbers use a synthetic Gaussian readout model
`[syn]`, which is optimistic.

| regime (readout error, eta) | oracle share of fwd windows | R gain (f_hard=0.5) | R gain (perfect veto) |
|---|---|---|---|
| mild (0.1-0.5%, eta <= 5) | 15-28% | +0.0 to +4.0 pp | up to +9.3 pp |
| elevated (0.5-1%, eta 10-50) | 22-47% | +0.2 to +4.4 pp | up to +10.8 pp |
| extreme (2%, eta 20-40) | 15-37% | +0.9 to +2.9 pp | up to +7.3 pp |

The oracle share never reaches 50% (max 46.7% at d = 15, p = 2e-4, eta = 50)
— even a *perfect* misread oracle leaves most forwarded windows unresolved,
because they are complex for data-error reasons too. The realistic rescue
never gains 6 pp. A dedicated 10M-shot safety run at the best d = 11 point
(p = 1e-3, eta = 10, FPR 3%, f_hard 0.5) confirmed the grid: +3.19 pp
coverage, 97.3% of rescues true, and **zero** wrong windows added
(95% upper bound 3.8e-7 per shot).
Rescues are overwhelmingly correct (94-99% true) and added no wrong windows
at the best points, so the ceiling is headroom, not accuracy.

## Test B — do soft priors help BP converge (fewer second-stage calls)?

Min-sum BP, per-shot readout posteriors replacing DEM priors, identical shots
per arm, cap 50 iterations, `[syn]`.

| code | eta | 2nd-stage rate, hard | soft (f_hard=0.5) | verdict |
|---|---|---|---|---|
| surface d=7 | 5 | 68.0% | 78.5% | soft **worse** |
| surface d=7 | 20 | 71.7% | 93.1% | soft **much worse** |
| BB [[72,12,6]] | 5 | 84.8% | 86.8% | no change (0.98x) |
| BB [[72,12,6]] | 20 | 79.5% | 79.5% | no change (1.00x); e2e LER **worse** (+27%) |

Soft priors never cut the second-stage rate (bar was 1.5x); on the surface
code they collapse BP convergence, and on the BB code at eta = 20 with half
the misreads hidden they *raise* the end-to-end logical error rate. One
genuine positive: with fully visible soft info at eta = 5, the OSD second
stage itself gets ~13% more accurate — soft info helps the *decoder's
accuracy* slightly, just not the *predecoding economics*.

## Prior art (why this was worth checking)

No published predecoder (Clique, Clique_L2, Promatch, Astrea, Pinball)
accepts soft readout input — all consume hard bits. Soft-syndrome BP exists
(Raveendran & Vasic arXiv:2205.02341; Berent et al. arXiv:2311.01328) but
reports thresholds/FER, never second-stage rate, bandwidth, or cryo cost.
Soft-information *full* decoding is well studied (Pattison et al.
arXiv:2107.13589, ~25% threshold gain; a transmon experiment, arXiv:2403.00706,
−6.8% LER). So "soft information for predecoding" was a real gap. Phase 6
closes it negatively.

## What could a paper claim?

Not "soft information rescues predecoding." The defensible claims are:
(1) a measured *negative* with a regime map — across readout error 0.1-2%,
realistic soft rescue buys at most ~4 pp of coverage, because forwarded
windows are mostly complex for data-error reasons (oracle < 50% everywhere);
(2) a caution — naive per-shot soft priors *destabilize* min-sum BP and can
raise logical error when misreads are partially hidden; and (3) the small
positive that soft priors modestly improve OSD accuracy. If the goal is
bandwidth, the coverage law (phases 1-5) says distance and gate error, not
readout softness, set the economics.
