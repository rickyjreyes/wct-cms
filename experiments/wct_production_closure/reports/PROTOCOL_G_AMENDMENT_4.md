# Protocol G, Amendment 4: scores so far, refined rule, holdout

Written after all runs of Amendments 1 to 3, before any run named under "New runs".

## Scores that stand

| Test | Frozen settings | Amended (1 to 3) |
|---|---|---|
| G1, level ratios | fails, 6 of 6 | **fails, 4 of 6** (0.89 to 0.95; tolerance 5%) |
| G1b, shifts (added by Amendment 2, not blind) | – | passes, 8 of 8 |
| G2, relations with charge | fails | passes |
| G2, relations without charge | fails | fails under Amendment 2, passes under Amendment 3 |
| G3 | fails with G1 (same meshes) | passes |
| G4 | – | passes |
| G5 | – | passes for n = 6 and for n = 10 without charge; **open** for n = 10 with charge |
| G6a | passes | |
| G6b | **fails**: ring number drifts by 0.11 (1% kick) and 0.20 (3% kick), limit 0.1; energy drifts by 4.4 × 10⁻⁴ (3% kick), limit 10⁻⁴ | |

G1 fails for the reason given in Amendment 3: it divides by the uncharged levels of the 20-turn ring, which cannot be extrapolated from h = 0.2. I had not noticed this when I wrote Amendment 3.

## Refined rule (retrospective)

`refined.py` leaves out h = 0.2 everywhere: h = 0.16, 0.125, 0.1 without charge, 0.16 and 0.125 with charge. Applied to the existing runs, G1, G1b and G2 all pass. **This is a repair chosen after seeing the runs. It is no independent evidence** and is reported separately.

## Holdout (prospective for the refined rule)

A ring with 17 turns at x = 2 has never been run. Finite-size coefficients fitted to n = 10, 14, 20 predict its numbers: [holdout_prediction.json](../../../audit/2026-12-31-production/theory/holdout_prediction.json). Accept: the four shifts within 0.01, the relations within 0.005. This tests the solver, the rule and the 1/n² form together. It does not test the formulas independently of the rings used for the fit.

## Two faults in the stability runs

1. **The ring number was read off a lattice integral** that gives 5.60 for a six-turn ring at h = 0.25 and moves when the ring moves. New: an exact integer, the signed count of points that map to a regular value (`ring3d.py`, `turns`).
2. **The time step was too long** for the 3% kick.

New runs of the 1% and 3% kicks at h = 0.2 with half the step. Accept: integer ring number −6 at every sample, not cut open, energy drift below 10⁻⁴; and the drift of the lattice integral falls by (0.2/0.25)² = 0.64 within ±0.25, as a mesh error does. G6b as frozen stays failed.

## G7

- One turn at s = 0.3 unwound on the mesh. That run is void as a comparison and is kept. New: h = 0.1.
- The compact start with three turns ends in a separate state 0.5 to 0.8% **above** the ring. An earlier note of mine said it becomes the ring. That was wrong.
- The compact starts with five and six turns had not come to rest. They are continued.

## New runs

Sectors 129 to 192 for n = 10, x = 1. Kicks and small vibrations at h = 0.2. One vibration in a larger box. One large displacement with an absorbing wall. Rings and compact starts for n = 1 to 6 at h = 0.2 or finer. The holdout. The sign change of the bending stiffness for all nine m₂.
