# 1. Strong-wave dynamics and relativistic consistency

Earlier results used here and not repeated: the closure functional F and its selected rings (Protocols C to E), and the LHC repository's results on the kinetic family, the carrier law, the static stress identity and the anisotropic inertia (`DYNAMICS.md`, LHC PR 14).
Code: `kinetic_metrics.py`, `vacuum_kernel.py`, `loop_worldsheet.py`, `relativistic_ring.py`, `carrier_string.py`, `tied_string.py`, `healthy_ring.py`, `healthy_modes.py`, `finite_size.py`.

## 1.1 Complete action

The most general conservative law of at most second order in time with the phase symmetry, for u = √ρ e^{iθ}:

L = Z_r(ρ)(∂ₜ√ρ)² + Z_t(ρ) ρ θₜ² − g(ρ) ρ θₜ − F[u]

- **Momenta:** P_r = 2Z_r ∂ₜ√ρ, P_θ = ρ(2Z_t θₜ − g). For Z > 0 there is no constraint. **Hamiltonian:** P_r²/4Z_r + (P_θ + gρ)²/(4Z_t ρ) + F. It is bounded below when F is.
- **Conserved:** energy, charge ∫P_θ, momentum, angular momentum.
- **First-order law:** Z = 0 turns P_r = 0 and P_θ + gρ = 0 into a second-class pair with bracket g. The phase space halves, and with it the number of modes. It is the limit g → ∞ of the second-order law.
- **Small waves on a carrier of density ρ₀ and frequency w:** both branches have ω² ≥ 0 exactly when the static cost of density waves, corrected for the charge, is positive.
- **Speeds:** the free kernel gives ω² = m₀² + (1+A)k⁴ − 2k², so the group velocity grows without limit. The bare law is not causal.

## 1.2 Are different kinetic metrics different theories?

Yes. Z is a metric on field space, and a change of variables cannot change its curvature. For Z = 1 + dρ the Gaussian curvature is −2d/Z³. So d = 0 and d ≠ 0 are inequivalent theories; the first- and second-order laws have phase spaces of different size.
F does not contain Z. **No static argument can select it.**

| Independent of the metric | Dependent on the metric |
|---|---|
| Equilibria, zero modes, signs of all static stability tests | Every absolute frequency |
| √6 between out-of-plane levels 3 and 2 of a thin ring | In-plane against out-of-plane: the inertia ratio X runs from 1.9 to 18.5 |

## 1.3 Can the bare law be made relativistic?

**A single speed of light does not exist in it.** A state with E² = M² + κp² needs κ = (rest energy)/(inertia) equal for all states and directions. The computed values are:

| State | κ |
|---|---|
| Rings, along the axis | 0.486, 0.281, 0.372 |
| Rings, in the plane | 0.115, 0.038, 0.081 |
| Balls of norm 400 to 800 | 0.116, 0.055, 0.015, −0.011, −0.027 |
| Control: a relativistic field, same code | 1.000000 |

**The wave kernel cannot be the vacuum response of a relativistic theory.** With positive norms the static response is a sum of s/(k² + μ²) with s ≥ 0, so it falls with k. The kernel (1+A)k⁴ − 2k² + m₀² makes it rise, by factors 2.2 to 6.0. Integrating out heavy fields does not help. Lean: `Vacuum.no_vacuum`, for any finite list of states.

**It can be the response of a charged medium.** A charged scalar with attraction and a massive vector field has the static cost k² + m² + g²/(k² + M²), least at k₀² = g − M², with quartic term (k² − k₀²)²/g. The medium selects a frame. In that reading WCT is an effective theory of a medium and its rings are not particles in the vacuum.

**Ring inertia becomes isotropic only by a change of theory.** The action must be Lorentz invariant; then inertia equals energy, checked in the full field to 1e-6 for rings and 1e-10 for droplets. This is a requirement added to WCT, not derived from it.

## 1.4 Ring at rest in a relativistic theory

Any relativistic theory with a confined phase wave gives a thin line with energy per length U, wave pressure and bending stiffness B. A neutral static ring of n turns has zero tension. Then with inertia = energy:

- out of the plane: ω² = (B/U R⁴) p²(p² − 1)
- in the plane: ω² = (B/U R⁴) p²(p² − 1)²/(p² + 1)

**Levels 2⁺ : 2⁻ : 3⁻ : 3⁺ = 1 : √(5/3) : 2√2 : √10** without electric charge. No parameter remains. Rotation adds bands M + bJ(J+1) with J^PC = 0⁺⁺, 1⁺⁻, 2⁺⁺, …, and E_p² = p²(p² − 1) · 2E_b · b, where E_b = πB/R is the bending energy, measurable from the masses of neighbouring windings (registry F-9).

**No go.** In a theory with two derivatives and a potential V ≥ 0 a static line cannot lose its tension: balance across the line gives T = D + 2V − (field and Skyrme terms), D the transverse gradients. Without the last terms T = 0 forces D = V = 0 (Lean: `Virial.tension`, `Virial.trivial_without_field`).

**A healthy theory that passes.** `tied_string.py`: |φ|² + |σ|² = 1, a gauge field for φ, the Skyrme term of that sphere, a mass for σ. Second order in time, positive energy, one vacuum, Lorentz invariant. On the axis of a vortex |σ| = 1, so the wave cannot fade; its number of turns is a conserved topological charge. Knotted and ring-shaped solitons of related models without the gauge field are known ([Gudnason and Nitta](https://arxiv.org/abs/1410.8407), [Radu and Volkov](https://arxiv.org/abs/0804.1357)).

| Check | Result |
|---|---|
| Straight line, 5 angular sectors × 9 wavenumbers | no negative direction; zero tension at q = 1.521, sound speed² 0.58, B = 3.44 |
| Ring energy by direct minimisation, 4 to 14 turns, independent code | bending energy 0.981, 0.995, 1.001, 1.004 of the thin-ring value after h → 0 |
| Ring vibrations from the full linearised equations, 3 coupling choices, 6 to 20 turns | only the symmetry modes at zero (1e-6 after h → 0), all others positive |
| Level ratios at 10 turns | 1.285, 2.760, 3.062 against thin-ring 1.291, 2.828, 3.162 |

The correction is C/n² with C = −0.45, −2.4, −3.0, nearly the same for the three coupling choices. It is larger than the error frozen in Protocol F; see amendment 1.
If the wave carries electric charge, its own magnetic field changes the levels as well: report 2, section 2.1, and amendment 2.

**What this is and is not.** The healthy theory keeps the WCT picture (a self-confined phase wave closed on itself with a whole number of turns). It does not keep the WCT kernel, which section 1.3 excludes in a vacuum. The level ratios are properties of every relativistic neutral ring, so they test that picture, not WCT's particular functional.

Not done: evolution in time of the healthy ring. Positive second variation in every sector up to p = 3 replaces it for small disturbances.

## 1.5 Turning ring

With charge, the ring turns with J = nQ and Ω = J/(M R²) at leading order. Out of the plane ω_p = 2pΩ(1 − JΩ/M), for every equation of state; checked in the full field to 0.1 to 0.5%.
Rings of one charged field are unstable in the plane. Vortex lines that carry a charged wave (`carrier_string.py`) are stable only close to a light-like current: 2, 5 and 13 of 21 scanned currents for three parameter sets. There JΩ/M = 0.497 to 0.504, so **the levels are evenly spaced and M² grows in proportion to J**. No level ratio then separates this ring from an oscillator.

## Verdicts

| Mechanism | Verdict |
|---|---|
| Kinetic metric from WCT statics | UNDERDETERMINED |
| Bare rings and balls as particles | OBSTRUCTED: no common speed of light |
| WCT kernel in a relativistic vacuum | OBSTRUCTED: spectral positivity |
| WCT kernel as a medium response | MATHEMATICALLY_DERIVED_ONLY |
| Relativistic neutral ring, level ratios | CONDITIONALLY_TESTABLE |
| Relativistic turning ring | CONDITIONALLY_TESTABLE, weak |
