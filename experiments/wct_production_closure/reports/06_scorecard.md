# 6. Scorecard of Protocol G

Written by `scorecard.py` from the stored verdicts. Each column is scored on its own. **A pass on the right does not undo a failure further left.**

- **Frozen:** settings and rules of [Protocol G](PROTOCOL_G.md), fixed before any run.
- **Amended:** the same predictions and tolerances with a repaired solver and finer meshes, Amendments [1](PROTOCOL_G_AMENDMENT_1.md) to [3](PROTOCOL_G_AMENDMENT_3.md). Each was written after a failure and before the runs it governs.
- **Refined:** rules of [Amendment 4](PROTOCOL_G_AMENDMENT_4.md). For G1 and G2 they were chosen **after** these runs had been seen, so that score is no independent evidence. For G6 the runs were new.

| Test | Prediction | Frozen | Amended | Refined |
|---|---|---|---|---|
| G1 | shift of level ratios with charge: solver / formula within 5% of 1 | **fail**, 0 of 6 | **fail**, 2 of 6; 0.892 to 0.951 | pass, 6 of 6; 0.977 to 0.989 (retrospective) |
| G1b | shift of each level, within 5% (added by Amendment 2, not blind) | – | pass, 8 of 8; 0.993 to 1.002 | pass, 8 of 8; 0.996 to 1.008 (retrospective) |
| G2, with charge | relations between levels, misfit below 0.02 | **fail**, 0 of 6 (with and without charge) | pass, 4 of 4; +0.0027 to +0.0142 | pass, 4 of 4; -0.0063 to -0.0044 (retrospective) |
| G2, no charge | the same | see above | **fail**, 0 of 2 (Amendment 2); pass, 2 of 2 (Amendment 3: -0.0030 to -0.0025) | pass, 2 of 2; -0.0030 to -0.0025 (retrospective) |
| G3 | symmetry motions at zero, below 2% of ω²(2⁺) | **fail** (same meshes as G1) | pass, 4 of 4; largest 0.14% | – |
| G4 | ratios at a second coupling (m₂ = 1), within 10% | not run | pass, 3 of 3; 0.965 to 0.974 | – |
| G5 | no negative direction in any angular sector | pass, 8 of 8 | – | – |
| G6a | vibration in time evolution within 8% of the linear value | pass, 2 of 2 | – | pass, 2 of 2 (finer mesh) |
| G6b | kicked ring stays whole, ring number and energy conserved | **fail**, 0 of 2 | – | **fail**, 1 of 2 (finer mesh, integer ring number) |
| G6c | strong disturbance | recorded, no prediction | – | – |
| G7 | compact lumps against rings, n = 1 to 6 | recorded, no prediction | – | n = 1, 2: a compact start ends in the ring itself. n = 3 to 6: every other state at rest lies above the ring, by 0.5 to 11.4% |

## Holdout: 17 turns at x = 2

The only prospective test of the refined rule. Numbers were frozen before the ring was run. It checks solver, extrapolation and the 1/n² form together. It does **not** test the closed forms independently of the rings used in the fit.

| quantity | predicted | found | difference | allowed | |
|---|---|---|---|---|---|
| shift of 2⁻ / formula | 0.9707 | 0.9699 | -0.0009 | 0.01 | pass |
| shift of 2⁺ / formula | 0.9768 | 0.9759 | -0.0009 | 0.01 | pass |
| shift of 3⁻ / formula | 0.9565 | 0.9559 | -0.0006 | 0.01 | pass |
| shift of 3⁺ / formula | 0.9507 | 0.9500 | -0.0006 | 0.01 | pass |
| misfit of the 3⁺ relation, x = 2 | -0.0085 | -0.0083 | +0.0002 | 0.005 | pass |
| misfit of the 3⁻ relation, x = 2 | -0.0049 | -0.0048 | +0.0001 | 0.005 | pass |
| misfit of the 3⁺ relation, no charge | -0.0129 | -0.0129 | -0.0000 | 0.005 | pass |
| misfit of the 3⁻ relation, no charge | -0.0080 | -0.0080 | +0.0000 | 0.005 | pass |

**pass, 8 of 8.**

## Failures kept

| What failed | Where it is stored | Cause, found afterwards |
|---|---|---|
| Frozen solver with charge | `charged/`, `charged/failed_no_axis_face/`, `verdicts/G1_G2.json` in the [audit folder](../../../audit/2026-12-31-production) | one face on the axis missing in the photon operator: shifts too large by up to 2.5 times, no convergence |
| Frozen mesh h = 0.2 | the same | the mesh pins rings of 14 and 20 turns |
| Extrapolation rule of Amendment 2, no charge | `verdicts/amended.json`, G2 | h = 0.2 is too coarse for 20 turns |
| G1 on the amended runs | `verdicts/amended.json`, G1 | it divides by those same uncharged levels |
| G6b, both kicks | `verdicts/stability.json`, G6b; `stability_frozen.json` | a lattice integral used as ring number; energy sum incomplete at the walls, time step too long |
| G6b on the finer mesh, 3% kick | `verdicts/stability.json`, refined | energy drift 1.5 × 10⁻⁴: the energy sum left out the magnetic energy of the outermost cells. Lattice ring number: the two meshes got different kicks |
| Prediction: no negative direction at s = 0.3, ten turns | `stability/full_n10_s.3_e.json` | mesh 0.1 is too coarse next to the boundary; none on 0.075 |
| Sector count at s = 0.1 | `stability/full_n10_s.1_*.json` | mesh 0.125 hid the two-wave direction, see `boundary/low_n10_m.1.json` |
| First G5 score for 10 turns with charge | `verdicts/stability_frozen.json` (incomplete there) | sectors 129 to 192 had not been counted yet |
| One turn at s = 0.3, h = 0.2 | `stability/lump1_s.3.json` | unwound through the mesh; void |

No test was dropped. Every number above is recomputed from stored runs by the test suite.
