# Protocol G, Amendment 5: corrections to production and statistics, more couplings, faster time step

Written during the runs of Amendment 4. No dataset was opened. Nothing here changes a score that already stands.

## Corrections to what the first version claimed

1. **Products of p-values.** Two rings were said to give 4.8σ or 5.3σ. A product of p-values is not a p-value. Withdrawn. Replaced by the procedure below.
2. **K factor.** Frozen: 1.2 ± 15%. Compared with the official slepton cross-sections my leading order needs 1.02. The frozen reach stays; a second column gives the corrected one.
3. **Sampled minimum.** "Mₙ ≥ 3.5 n m" was used like a theorem. It is the least of 66 sampled couplings, depends on the cutoff convention, and sits where the quantum's own pair threshold lies above the cutoff. Proved is 2Mₙ ≥ n E_U only.
4. **Calculable range.** Rates of the charged quantum are predictions only for E_U of at least about 4m. The published limit is carried over only there.

## Procedure for identifying a ring (fixed before any line data)

1. Input: energies of the lines with their full covariance. It contains photon statistics, the common energy scale, nonlinearity and the finite-size offset (known to 30%).
2. Statistic T: least χ² over U > 0, x ≥ 0 and over **every** ordered choice of four among the N lines seen.
3. Chance p: T of simulated lists of N unrelated lines. Report the largest of the three priors in `identification.py`.
4. Several rings: Fisher's combination of the p of step 3, each with its own look-elsewhere.
5. p says how well a non-ring list can imitate a ring. **It is not the significance of a discovery.** That needs a measured background under each line.

## Runs added

- Every angular sector for n = 6 without charge at (s, m₂) = (0.3, 0.1), (3, 0.1), (1.8, 0.9), (1, 1), and for n = 10 at (0.1, 0.1), where the bending stiffness is negative.
- Softest levels of solved rings near the change of sign, `boundary_rings.py`. Reason: at s = 0.3 the six-turn ring showed negative directions.
- Zero of the bending stiffness for nine m₂, `stiffness_boundary.py`.
- Checks that share no code with the thing checked: `loop_modes.py`, `solver_checks.py`, `production_checks.py`.

No pass mark was set for these runs beforehand. They map; they do not test.

## Time step

`ring3d_simd.c` computes the same step as `ring3d.c`, eight sites at a time. After 10 steps the two differ by 10⁻¹⁴. It is used for all evolution runs from here on. Three runs of Amendment 4 (kicks of 1% and 3%, one vibration, all at h = 0.2) had been started with the slower code. I stopped them after 18 minutes or less, without looking at any output, and started them again with the same settings.

## Added while the runs were going on

- **Memory.** The last holdout run (17 turns, x = 2, h = 0.125) was killed twice for lack of memory and repeated with the same settings and code. No partial output existed.
- **Runs dropped.** Four scans of 10 and 20 turns at s = 0.1 and 0.3 were stopped or never started. They would have repeated `boundary_rings.py`.
- **Wall of the first solver.** For ten turns without charge the two solvers differed by 1% in ω²(2⁺). The cause is the first solver's wall at distance 6: at distance 9 the difference is 0.04% at h = 0.25. Repeated with the wall at 9 and extrapolated in h², all four levels agree to 0.015%. The runs with the wall at 6 are kept.
- **Slip in `loop_modes.py`.** The stored inertia for a shift along the axis read −20.8 instead of 0. The mean square of the displacement is 1 there, not 1/2 as for a wave. Corrected. F, G and k are for p ≥ 1 and did not change.
- **Real matrices.** The ring's Hermitian matrices become real when some components are multiplied by i (`realform.py`). Levels agree to 10⁻¹⁴ and pivot counts are identical. This saves memory and is used from here on for `boundary_rings.py` and `sectors.py`.
- **More sectors, with a prediction.** Every sector of the ten-turn ring without charge at (s, m₂) = (0.3, 0.1), (1, 10), (3, 3) and (10, 0.1), mesh 0.1 (0.2 for s ≥ 3). All lie above the boundary s₀(m₂). Prediction, written before the runs: no negative direction in any of them. One negative direction that survives a finer mesh would mean that the boundary drawn from B alone is wrong for ten turns.
  - **Outcome at s = 0.3: the prediction failed on this mesh.** One negative direction, two waves in the plane (2⁺). At h = 0.077 the same level is positive (`boundary/n10_m.1.json`). The full count is repeated at h = 0.075; that run decides.
  - **Result of that run: no negative direction in sectors 0 to 128.** The prediction as written still failed on its own mesh. The failure is a mesh effect: rings close to the boundary need a finer mesh than the 0.1 I had fixed.
  - **Outcome at the three other couplings: as predicted**, no negative direction in either reflection.
- **Finer boundary runs.** Near the boundary all three meshes can give a negative level while the extrapolation is positive. Those points are repeated with every mesh multiplied by 0.64, and an error is given for each limit: the difference between the line through three meshes and the line through the two finest.
- **Levels at s = 0.12 and 0.1.** The count at s = 0.1 (one mesh, 0.125) gave negative directions with three to six waves but none with two, although two waves are negative at s = 0.15. The levels are solved on three finer meshes to see which is right (`boundary/low_n10_m.1.json`). No prediction.
  - **Outcome: the count at s = 0.1 missed one direction in each reflection.** On all three finer meshes and in the limit two waves are negative too (−0.022 and −0.021). At h = 0.125 the same ring has them at +0.040 and +0.060: a mesh that is too coarse for the ring can hide a negative direction, not only invent one.
  - **Consequence.** The counts at the couplings called stable were done on one mesh each. Their softest levels (two, three and four waves) are therefore solved on three meshes as well, h = 0.16, 0.125 and 0.1 (`boundary/other_*.json`). Rule, written before any of their results was seen: a coupling keeps the word "stable" only if all six extrapolated levels are positive by more than their error.
- **Boundary of the stable region.** The first version of the summary took the most negative level instead of the one that crosses zero at the largest s. That changes only the ring with 20 turns.
- **G6b on the finer mesh: the 3% kick fails again.** The ring stays whole and its integer ring number is −6 at every sample. But the energy drifts by 1.5 × 10⁻⁴ (allowed 10⁻⁴), and the lattice integral drifts 1.05 times as much as on the coarser mesh (allowed 0.64 ± 0.25). The 1% kick passes all five conditions. Both scores stay as they are; there is no further amendment to this test.
  - **A deviation of mine:** Amendment 4 promised half the time step. The runs used 0.03 against 0.05, which is 0.6. A drift that goes with the square of the step would be 1.6 × 10⁻⁴ at 0.03 and 1.1 × 10⁻⁴ at half the step, so the promised step would not have passed either.
  - **The ratio condition was badly designed.** The kick is drawn site by site, so the same seed gives a different motion on another mesh. The two drifts belong to two different motions.
  - **Diagnosis, not a score:** the first 45 time units of the 3% kick on one mesh with steps 0.06, 0.03 and 0.015 (`stability/diag_kick03_*.json`). If the drift falls fourfold each time, it is the integrator's error.
  - **Outcome: it is not the integrator.** The drift is 3.9, 2.7 and 2.7 × 10⁻⁴; it does not go away with the step. My explanation in Amendment 4 ("the time step was too long") was at most a part of it.
  - **Cause: my energy sum was incomplete.** The motion conserves an energy that contains the magnetic energy of the plaquettes based on the outermost layer. `energies()` left that term out, so the sum dips when waves reach three of the walls and recovers when they leave. The motion itself was right. `ring3d.py` now records the term as `wall`, next to the old sum. The same kick repeated with it: 5.6 × 10⁻⁶ instead of 2.7 × 10⁻⁴ over 45 time units (`stability/diag_wall_kick03_dt.03.json`); the old column is reproduced. The full run at h = 0.2, repeated in the same way (`diag_wall_kick03_h.2.json`), is the same motion to the last digit and drifts by 6.8 × 10⁻⁵ instead of 1.5 × 10⁻⁴.
  - This was found after the failure. **The score of G6b does not change.**
- **Compact shapes with five and six turns.** At h = 0.25 they were not at rest: 519 and 612, still falling by 0.1 per step of relaxation, against rings of 488 and 584. The runs `lump5_h.25_long`, `lump6_h.25_long` and `lump5_h.2` were stopped, because strong friction holds soft motions back. They are replaced by runs with a second stage of weak friction (0.1), at h = 0.25 and 0.2, names `*_gentle`. Whatever they give is reported; no prediction.
- **Scoring slip.** The first version of `stability_verdicts.py` could not read the two integer counts stored per sample. It now requires both to be −6. The criterion is unchanged.

