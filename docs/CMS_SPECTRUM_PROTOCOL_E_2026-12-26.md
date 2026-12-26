# Protocol E: admissible maps from ring modes to muon pairs

26 December 2026. Written and pushed before `compare.py` was run. **This is a retrospective comparison:** the recorded k = 7.0258 and √6 → 7.0134 were known beforehand, so closeness between them is not evidence. No CMS event file is opened and no residual is
recomputed; the reserved files stay reserved.

## 1. Admissible maps

With one photon, the muon-pair spectrum is fixed by the matrix elements of the electromagnetic current. A mode can enter in three ways.

| Map | Mass variable | Condition | Feature |
|---|---|---|---|
| Direct decay | E₀ + ħω | spin 1, negative parity and C | narrow line |
| Transition between levels | up to ħ(ω − ω′) | photon of multipole order L ≥ ΔK | smooth edge, (1 − m²/m_max²)^(L+1/2) per unit of ln m |
| Differences of direct lines | ħ(ω − ω′) | three or more lines | spacing, not a ratio of masses |

A power of ω, a binding energy, or an eigenvalue of H_γ is not a muon-pair mass. For the transition map to the ground state, m_max = ħω, so k = 2π/|ln(ω′/ω)| and β = 1/2 in terms of the eigenvalue. This holds for a neutral ring and a recoil energy that can be neglected.

## 2. Predictions (`predictions.json`)

| # | Prediction | Free input |
|---|---|---|
| 1 | Edges at m₂ · √(p²(p²−1)/12): 1, 2.449, 4.472, 7.071, … for a large neutral ring with weak self-field | m₂ |
| 2 | Photon order: M_p for out-of-plane modes, E_p for in-plane modes | none |
| 3 | Shortfalls of ln(ω₄/ω₃) and ln(ω₃/ω₂) from the large-ring values stand as 7 : 5 | none |
| 4 | In-plane modes: ω₃/ω₂ = 3.16, 3.34, 3.18 in the three examples; 2√2 if the inertia is isotropic | couplings |
| 5 | Only opposite-sign pairs carry the edges | none |
| 6 | The edges are smooth: if every pair came from them, the wave at k = 7.01 would be at most 0.74% of the plateau | none |
| 7 | Ball states: levels converge geometrically to a threshold, factor exp(−2θ), cosh θ = m₀√(1+A), spin l | gap m₀ |

## 3. Rules

The map explains the recorded recurrence only if all four hold.

* **E1, frequency.** A family reproduces k = 7.0258 with the number of turns, current and self-field fixed independently. If they are not fixed, E1 fails, however close the number is. The chance that one of the derived families lies this close is reported.
* **E2, charge.** The same-sign wave is below 3 standard deviations. Measured value: Protocol D.
* **E3, size.** The largest possible wave reaches the measured size.
* **E4, regularity.** The edges are equally spaced in ln m within 10%, as a single frequency over the window 2 to 120 GeV requires.

A failure concerns the map from modes to muon pairs. It does not touch the mode spectrum.
