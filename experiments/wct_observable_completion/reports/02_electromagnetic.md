# 2. Electromagnetic coupling

Code: `photon_transitions.py`, `self_field.py`. Every rate and every line shape was also computed by summing the radiation of the moving loop over directions, without a multipole expansion; agreement 3e-6 for rates, 3e-5 for shapes.

## 2.1 Interaction

- **Assumption, not derived:** the exact phase symmetry of the confined wave σ is the electromagnetic one. Then ∂σ → (∂ − ieA)σ is the only gauge-invariant coupling with one derivative, and the Ward identity ∂J = 0 holds on every solution.
- **Charge quantisation** is that of the σ quanta; nothing in the ring fixes e. The ring's own winding does not quantise charge.
- The ring at rest is neutral and carries the current I = eM/(2πn), so its magnetic moment is μ = eMR²/(2n) (units ħ = c = 1, e² = α).
- **Back-reaction.** At fixed winding the field adds −(I²/2)∮∮dl·dl'/4π|r − r'|. The zero-tension condition absorbs its logarithm. What is left changes the levels through one number, x = I²R²/(4πB):
  out of the plane p²(p² − 1) + xF_p, in the plane p²[(p² − 1)² + xG_p]/(p² + 1), with
  F_p = (2p² − 3/2)S_p − p²/2 (Protocol E), G_p = (2p² − 1/2)S_p − p²/2 − 1 (new), S_p = 1 + 1/3 + … + 1/(2p − 1).
  G_p was identified from numbers for p = 1 to 5 (agreement 0.1 to 0.3%, improving with the core size); it is not proved.
- **x is not small.** In the healthy theory x = (0.16 to 1.6)n²/e_s² for unit charge, e_s the strong gauge coupling: at least about 0.2 for a semiclassical ring of 10 turns. The parameter-free ratios are the point x = 0 of a curve. x follows from masses: see [amendment 2](PROTOCOL_F_AMENDMENT_2.md).
- The field's share of the inertia, αMR/(2πn²), is not computed and is carried as an error.

## 2.2 Which transitions

A vibration with p waves has K = ±p about the axis and J ≥ p. Parity: in the plane (−1)^p, out of it −(−1)^p. Charge conjugation reverses the current, so every level is a doublet C = ±.

| Level | Photon | Matrix element from |
|---|---|---|
| 2⁻ | M2 | tilt of the current |
| 2⁺ | E2 + M3 | charge separated by the bend, and change of the current's shape |
| 3⁺ | M3 | tilt of the current |
| 3⁻ | E3 + M4 | as 2⁺ |

Decays to a ground-band state of the same C need two photons. They are allowed, cost one more power of α, and were not computed; the branching numbers below are among one-photon decays. The rotational states 1⁺⁻ and 2⁺⁺ of the ground band decay by M1.

## 2.3 Rates

With ζ² = 1/(2ME), ξ² = ζ²/(1 + 1/p²), k the photon momentum:

| Level | Rate |
|---|---|
| 2⁻ | (2/5) μ² k⁵ ζ² |
| 2⁺ | (13/840) μ² k⁷ R² ξ² |
| 3⁺ | (2/105) μ² k⁷ R² ζ² |
| 3⁻ | (1/1701) μ² k⁹ R⁴ ξ² |

- Γ(2⁺)/Γ(2⁻) = (39/3500)(E₂₊R)². All couplings and μ cancel. For x > 0 the factor is (13/420)(E₂₊/E₂₋)⁴(E₂₊R)².
- Γ(2⁻) = αM(kR)⁴/(20n²). For M = 100 GeV, n = 10 and kR = 0.1 this is 36 eV, a decay length of nanometres: the pairs are prompt.

## 2.4 Lepton-pair spectra

With y = 1 − m²/E² and per ln m, relative to a massless photon:

- 2⁻: y^{5/2}; 3⁺: y^{7/2}
- 2⁺: (7/39) y^{3/2}[(4y − 3)² + 6(1 − y)] + (32/39) y^{7/2}
- 3⁻: (2/5) y^{5/2}[(1 − 9y/4)² + (3/4)(1 − y)] + (3/8) y^{9/2}

There is 1e-4 to 5e-3 of a muon pair per photon, depending on the level energy.

## 2.5 Branching to the rotational band

Before phase space, a 2⁻ photon ends in the ground band as J' = 0 : 2 : 4 = 2/5 : 4/7 : 1/35 (C odd level) or J' = 1 : 3 = 4/5 : 1/5 (C even level). These are Clebsch-Gordan numbers and hold for any axially symmetric rotor.

## Verdict

EM transitions: CONDITIONALLY_TESTABLE. Rates need M, n and R; shapes and branching need no input beyond the level energy. Self-field curve: CONDITIONALLY_TESTABLE. A mode energy is a photon energy or an end point here, never a particle mass.
