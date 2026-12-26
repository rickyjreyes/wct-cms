# Density-weighted rest energy and the CMS dimuon spectrum: derivation

Code: `experiments/wct_geometry/geometry.py`, `quarkonium.py`. Assignments: [Protocol A](CMS_GEOMETRY_PROTOCOL_A_2026-12-26.md), committed before any
eigenvalue was computed. No CMS frequency enters any calculation below; k0 = 7.0258 is used only to compare at the end.

**Source.** No manuscript titled "Scale–Winding Geometry of Physical Spectra" was found in the repositories, on GitHub code search or on
Zenodo. The operator, the rest-energy law and the winding law were taken from the task statement; the same relations are reviewed in
the author's NIST repository under the title "Scale-Invariant Spectral Geometry of Curvature–Torsion Confinement".

## 1. Where 2/3 comes from

Let a unit vector field be locked to the Frenet frame, Q = aT + bN + cB with constant a² + b² + c² = 1. With T' = κN, N' = −κT + τB, B' = −τN:

    Q' = −bκ T + (aκ − cτ) N + bτ B,      |Q'|² = b²(κ² + τ²) + (aκ − cτ)².

The curvature term is an average over polarization, and its coefficient depends on the state:

| Polarization | W(s) |
|---|---|
| equal weights on T, N, B | (2/3)(κ² + τ²) |
| transverse to the curve (N, B) | κ²/2 + τ² |
| longitudinal (T) | κ² |

So 2/3 is exact **for an unpolarized spin-1 field**; it is not a universal constant.

## 2. Rest energy

For an amplitude R_j on the curve, H_γ R_j = λ_j R_j. Multiply by R_j*, integrate over the closed curve; the boundary term vanishes:

    λ_j = ∫|R_j'|² ds / ∫|R_j|² ds + (2/3)⟨κ² + τ²⟩_j ,   E_0,j = ħc √λ_j .

This is an identity for every eigenfunction (checked numerically to 9·10⁻¹²). It gives no information by itself: the content lies in which
curve and which density belong to which physical state.

## 3. Coordinate and winding

The measured coordinate is x = ln m with m = E_0/c², hence x = const + ½ ln λ and **β = 1/2** (β = 1 for ln q²). β is fixed by the observable.
Two levels then define k_n = 4πn/|ln(λ₂/λ₁)|. Three facts limit this law:

1. Any two positive numbers have such a k. A measured recurrence needs **many** levels in geometric progression.
2. One closed curve does not give one. On a circle λ_m = (m² + w)(2π/L)², so λ_{m+1}/λ_m → 1. The local frequency rises from 13.7 for the first pair to 47.6 for the eighth. By Weyl's law this
   holds for every smooth closed curve.
3. n is not fixed by the operator. Protocol A sets n = 1, the first return. Letting n run over the integers after seeing the target would only add chances to hit it.

A common dilation leaves every k unchanged; only shape and density change it.

## 4. Which dimuon states have a curve

* **Continuum** (Drell–Yan, heavy-flavour pairs; almost all of the scored spectrum). The pair mass is a continuous kinematic variable of
  unbound partons. There is no closed curve and no discrete spectrum, so the operator predicts **no recurrence**. Conventional physics predicts the same, so its absence does not support the geometry.
* **Quarkonia** (J/ψ, ψ(2S), Υ(1S,2S,3S)). Bound spin-1 states with a density. For J_z = ±1 the spin-magnetization current
  ∇ × (ρ ẑ) has magnitude |ρ'(r)| sin θ and circular lines, κ = 1/(r sin θ), τ = 0. Weighted with this current,

      ⟨κ²⟩ = 2 ∫|ρ'| dr / ∫|ρ'| r² dr .

  The S wave has no phase along the circle, so R' = 0. The densities come from the Schrödinger equation with published potentials
  (Eichten and Quigg 1995; parameters and |R(0)|² checked against the paper).

## 5. Results

| State | ħc√λ, Cornell (GeV) | Measured mass (GeV) | Ratio |
|---|---:|---:|---:|
| J/ψ | 1.097 | 3.097 | 0.35 |
| ψ(2S) | 1.008 | 3.686 | 0.27 |
| Υ(1S) | 2.425 | 9.460 | 0.26 |
| Υ(2S) | 1.994 | 10.023 | 0.20 |
| Υ(3S) | 1.773 | 10.355 | 0.17 |

The formula returns the inverse size of the bound state, not its rest energy, which is mostly quark mass. Even the order is wrong: excited states are
heavier but larger, so their computed energy is lower.

| Assignment | k | Within 5% of 7.026? |
|---|---:|---|
| **Primary: J/ψ–Υ(1S), Cornell, current weight, n = 1** | **7.919** | no (+12.7%) |
| Collective, five states | 7.974 | no |
| Charge-density weight, κ = 1/r | 8.81 | no |
| Martin potential | 12.50 | no |
| Logarithmic potential | 10.60 | no |
| Measured J/ψ and Υ(1S) masses | 5.63 | no |
| Circle, first pair: unpolarized / transverse / longitudinal | 13.71 / 11.44 / 18.13 | no |

Erratum: the first run of the charge-density variant used ⟨1/r⟩² instead of ⟨1/r²⟩ and gave 9.19; `density_erratum.py` has the corrected value. It was never decisive.

**A hit that does not count.** Υ(1S)/ψ(2S) in the Cornell current variant gives 7.16. It is one of 60 pairs over all variants, was not assigned
in advance, and has the wrong absolute energies. In a survey of 122 closed curves 5% of all level pairs fall within 5% of k0, so such hits are expected.

## 6. Does √6 follow from the operator?

No. For β = 1/2 a mass ratio √6 needs λ₂/λ₁ = 6 exactly. On the circle this means m² + w = 6(m'² + w), which has no solution for spin 0, spin 1/2, spin 3/2 or
spin 1 in any of the three polarizations (proofs by residues or descent, in `geometry.json`). A solution exists for a locked spin-2 field, modes 4 and 1, which has no role here. The nearest spin-1 ratio is 5.8 (modes 1 and 3), k = 7.15, a nearest
number and not a derivation. In the author's own root-operator construction √6 is a gain of √m, so the mass gain is 6 and k = 3.51.

The frozen k0 corresponds to λ₂/λ₁ = 5.981 and a mass ratio of 2.446.

## 7. Verdict under Protocol A

| Rule | Result |
|---|---|
| G1 frequency within 5% | **fail** (12.7% above) |
| G2 five rest energies within 10% | **fail** (65 to 83% too low) |
| G3 log ratio within 5% | **fail** (0.793 against 1.117) |
| G4 phase within π/4 | **fail** (0.88 rad) |
| G5 √6 from an assigned pair | **fail** |
| G6 better held-out prediction | **fail** ([report](CMS_GEOMETRY_REPORT_2026-12-26.md), P4 and P5) |

## Addendum, same day: the manuscript

The author supplied the complete manuscript (21 pages, SHA-256 `3ba611c9fdcaa3f01497ebfdc8e407686f89f59d59756998e4a958cac0f00400`) after this derivation was written. It has been read in full. Comparison:

* Operator, factor 2/3, dilation law, k_n and the density-weighted identity agree (its Eqs. 10, 17, 21, 27). Its fixed-loop obstruction (Theorem 4) is the statement used here that one loop cannot give a geometric progression.
* Weighted frames differ in form. The manuscript weights the columns, V = (w_T + w_N) kappa^2 + (w_N + w_B) tau^2; here a single vector field Q = aT + bN + cB was used. The polarization averages used in Protocol A are the same.
* The manuscript does not assign J/psi and Upsilon(1S), circles, or a mode pair. That assignment was made here. Its failure is a failure of this assignment only.
* The manuscript states that loop, polarization, mode and observable map are independent physical inputs, and that no common mechanism is established. Nothing here contradicts it.
