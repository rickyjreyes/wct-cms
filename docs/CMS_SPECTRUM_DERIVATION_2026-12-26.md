# The collective spectrum of wound states and its admissible observables

This continues the [closure derivation](CMS_CLOSURE_DERIVATION_2026-12-26.md) and uses its units and symbols. Part A is mathematics and stands on its own. Part B is about observables. The comparison with CMS is only in the [report](CMS_SPECTRUM_REPORT_E_2026-12-26.md).

Labels: **[P]** proved here; **[S]** checked by computer algebra (`identities.py`); **[F]** formal expansion, confirmed numerically; **[N]** numerical; **[L]** literature; **[A]** physical assumption.

The time law is still an assumption: τ|ψₜ|² + (ig/2)(ψ*ψₜ − ψψₜ*) − m₀²|ψ|² − F, with G = g + 2τΩ. "Neutral" means G = 0.

# Part A. Mathematics

## 1. The full collective operator [S, F]

Curve r = R + ξ, z = ζ; phase nφ + χ; density μ + m. Let g(μ,q) = e − νμ be the energy of a straight tube, P = Gμq, and let the bending stiffness B(μ,q) depend on density and phase rate. Second-order expansion of

L = ∮ τ[S(ξₜ² + ζₜ²) + μχₜ² + S_m mₜ²] ds − G∮(m + μξ/R)χₜ ds + P∮(ξₜξ′ + ζₜζ′) dφ − ∮[g + ½Bκ²] ds

with p waves around the ring gives (ω²K + ωW − H)z = 0 for z = (ξ, χ, m, ζ):

| H | ξ | χ | m | ζ |
|---|---|---|---|---|
| ξ | [B j² − 2qB_q j]/R³ + q²g_qq/R | ip(B_q j/R³ − q g_qq/R) | B_m j/R² − q g_qm | 0 |
| χ | c.c. | p²g_qq/R | −ip g_qm | 0 |
| m | c.c. | c.c. | R g_mm | 0 |
| ζ | 0 | 0 | 0 | **B p²(p²−1)/R³** |

with j = p² − 1, K = 2τR diag(S, μ, S_m, S), W_ξξ = W_ζζ = −2Pp, W_ξχ = iGμ, W_χm = −iGR.

* H annihilates the phase (p = 0), the in-plane shift (p = 1) and the tilt (p = 1).
* All coefficients come from the straight tube (`tube_series.py`). B = 381.6 agrees with 381.2 of LHC PR 14, found another way.
* At n = 40 it reproduces the four slowest in-plane frequencies of the full second variation, with splitting and signs, within about 12% for G = 0, 0.02 and 0.1 (`current_check.py`). At G = 0.5 the fastest of them meets other gapped modes and is off by up to 80%.
* The coupling B_q is large. The in-plane bending modes therefore converge slowly, with corrections of order 10³/R². At n = 40 and A = 4 the squared frequencies agree within 2 to 10% with the coupling and 17 to 24% without it. At A = 1 the in-plane expansion is not usable at the sizes computed.

## 2. Time-dependent problem

The modes are solutions of a quadratic eigenproblem that conserves energy and charge. **Check [N]:** the nonlinear field equation was integrated in three dimensions, 80 × 80 × 30 points and 4381 steps, for a 14-turn neutral ring that was bent at the start.

| | ω₂ | ω₃ | ω₃/ω₂ |
|---|---|---|---|
| Second variation | 0.02386 | 0.05220 | 2.188 |
| 3D evolution, displacement 0.3 | 0.02387 | 0.05202 | 2.179 |
| 3D evolution, displacement 1.5 | 0.02384 | 0.05208 | 2.185 |

Energy is constant to 6 × 10⁻⁵. The ring stays intact for more than two periods.

## 3. Finite winding

**Theorem 1 [F].** For a neutral ring whose out-of-plane sector has one soft branch,

ω_p² = (B/2Sτ) p²(p²−1)/R⁴ · [1 + (αp² + γ)/R² + O(R⁻⁴)],

where α is the next coefficient of the bending mode of the *straight* tube, λ(k) = (B/2S)k⁴(1 + αk² + …). Hence

**ω_p/ω_q = √[p²(p²−1)/q²(q²−1)] · [1 + α(p²−q²)/2R²].**

*Derivation.* The other modes are gapped, so the reduced operator is local, and its eigenvalue at order R⁻⁶ is an even polynomial in p of degree 6. A shift (p = 0) and a tilt (p = ±1) cost nothing at every R. So p²(p²−1) divides it, and αp² + γ is left. For R → ∞ at fixed k = p/R it must become the
tube. γ drops out of all ratios.

| | A = 4, norm 998 | A = 4, norm 1150 | A = 1, norm 509 |
|---|---|---|---|
| α from the tube | −40.7 | −42.7 | −56.0 |
| ω₃/ω₂ predicted at n = 40 | 2.4005 | 2.3958 | 2.3309 |
| ω₃/ω₂ computed at n = 40 | 2.4040 | 2.3991 | 2.3443 |

**Rule without any coefficient:** the shortfalls of ln(ω₄/ω₃) and ln(ω₃/ω₂) from their limits stand as 7 : 5. Computed for A = 4, norm 998: 1.18, 1.25, 1.31, 1.39 at n = 14, 20, 28, 40.

![Finite rings and time evolution](../audit/2026-12-26-spectrum/figures/fig1_ring_law.png)

## 4. When √6 survives

**What it needs.** The argument of section 3 at lowest order uses only: a local, gapped filament; shift and tilt symmetry; bending in equilibrium with zero applied tension; inertia of second order in time. F enters only through B/S. **So √6 is a universal number of such rings, not a
signature of WCT.**

| Change | Effect on ω₃/ω₂ | Status |
|---|---|---|
| Finite winding | √6(1 + 5α/2R²), lower in all examples | [F, N] |
| Extra local inertia, such as \|∇ψₜ\|² | changes α only | [F] |
| Net charge or current, P ≠ 0 | splits into two branches between 3/2 and 4; the product of the branches keeps √6 | [F, N] |
| Magnetic self-field | falls from √6 to 1.766 | [S, F] |
| Loop covered m > 1 times, thin limit | unstable, two modes or more turn over | [P] |
| Figure eight | unstable | [N] |
| Other closed thin loops, knots included | unstable without self-contact | [L] |
| In-plane polarization | a different ratio, section 5 | [F] |

**The circle is selected, not assumed.** The phase fixes the length nλ₀, so the shape minimizes ½B∮κ² ds at fixed length: an elastic loop. For a planar one, the slope y = w′ of a small out-of-plane displacement w feels

M = −∂ₛ² − (3/2)κ² + Λ,  ∮y ds = 0,  (S)

and the components of the tangent, cos θ and sin θ, are zero modes of M. This is also the correct counterpart of H_γ: it acts on the *slope*, and curvature enters with −3/2 instead of +2/3.

**Theorem 2 [P].** A planar elastic loop whose tangent turns |m| ≥ 2 times is unstable. *Proof.* The two zero modes have 2|m| ≥ 4 zeros. By Sturm oscillation on a circle, at least three eigenvalues of M are negative. The condition ∮y = 0 removes at most one. ∎

In three dimensions the single circle is the only stable closed elastic loop ([Langer and Singer](https://projecteuclid.org/download/pdf_1/euclid.jdg/1214438990), as summarized by [Miura](https://arxiv.org/abs/2408.03020)). Loops that touch themselves can be stable, and so are compact two-turn states (LHC PR 14). They are outside the thin limit.

**Magnetic self-field [A, S].** With ∇ → ∇ − ieA the loop has the energy −½(eI)² ∮∮ dl·dl′/4π|r−r′| at first order in e². The tension that keeps R stationary cancels its logarithm, and

ω_p² ∝ p²(p²−1) + χ w_p,  χ = (eIR)²/4πB,  **w_p = (2p² − 3/2) Σⱼ₌₁ᵖ 1/(2j−1) − p²/2.**

w₁ = 0, as a tilt requires; w₂ = 20/3, w₃ = 104/5. χ grows as R², so for any fixed e a large enough ring loses √6. The two conditions compete: R² ≫ |α| and (eI)²R² ≪ 4πB.

Finite winding (α < 0 in all three examples) and self-field both lower ω₃/ω₂.

## 5. The other polarization

A neutral ring bends in its plane with ω_p ∝ (p²−1)/√(1 + X/p²), X = μq²/S. X also fixes the anisotropy of the inertia, M_across/M_along = ½(1 + X).

* Computed: X = 4.2, 7.5 and 4.6, so ω₃/ω₂ → 3.16, 3.34 and 3.18.
* A relativistic rest mass requires equal inertia in all directions, X = 1. Then **ω₃/ω₂ → 2√2**, and the two polarizations are locked: ω_in/ω_out = √(3/5) for p = 2 and √(4/5) for p = 3.

This gives a test that any relativistic completion must pass.

## 6. Rest energy and excitation energy

**Theorem 3 [F].** A neutral thin ring has **E₀ = F + m₀²M = 2πn·I**, I being its circulating current ∂e/∂q. *Derivation.* Zero net tension means e − νμ = q ∂e/∂q; multiply by the length 2πn/q. Rings at n = 40 agree within 1.0 to 4.3%.

So the rest energy is a density-weighted phase circulation, not an average of curvature. It is linear in n, while ω_p ∝ n⁻².

**Theorem 4 [P].** If the empty state is absolutely stable, E₀ ≥ M(E/M − ε_s) > 0, with ε_s the lowest energy per norm. *Proof.* Stability means m₀² ≥ −ε_s. ∎ So direct masses E₀ + ħω never have the ratio ω₃/ω₂ in a stable vacuum.

## 7. Another geometry: balls

Real states ψ = u(r) have no winding, current or charge. At A = 4, b = 0.1 they are stable for norms between about 380 and 800 **[N]**, with 0.233 ≤ m₀² ≤ 0.259. The empty state is then only metastable.

* Phase modes are odd under charge conjugation. The l = 1 phase mode has the quantum numbers of the photon, **1⁻⁻**, and couples to it directly. There is one below the threshold.
* The frequency ratios of the bound modes are not fixed. The largest is 1.08 at norm 380, 1.33 at 600 and 1.71 at 700. Towards norm 820 the l = 2 mode goes soft and the ratio grows without limit, so it passes through every value, √6 included. (The entry `largest_mode_ratio` in
  `predictions.json` leaves out this end of the range.)
* E₀ changes sign near norm 650. There mode energies alone would set the masses, but only one mode is 1⁻⁻.

**Theorem 5 [F]: the only geometric ladder.** Free waves are softest on a sphere |k| = k_c, k_c² = 1/(1+A). Hence every spin l has a weakly bound mode, at a distance ε_l below the threshold, and

**ε_{l+1}/ε_l → e^{−2θ},  cosh θ = m₀√(1+A).**

*Derivation.* ε_l = (k_c² I_l)² with I_l = ∫V j_l(k_c r)² r² dr. The state decays as e^{ik_b r} with (1+A)k_b⁴ − 2k_b² + m₀² = 0, so V falls as e^{−2 Im(k_b) r}. Then ∫e^{−ar}J²_{l+½}(k_c r)dr = Q_l(1 + a²/2k_c²)/πk_c decays as e^{−lθ} with
cosh θ = 1 + a²/2k_c² = m₀√(1+A). The oscillating part of V decays faster in l. ∎ Numerically at norm 600 the decrement tends to 0.8838 after removing the power law l⁻³; 2θ = 0.8845.

This is a derived discrete scale factor. It is a ladder **in spin**, and in the **distance from a threshold**, not in mass. Its log-frequency π/θ depends continuously on m₀ and runs from 6.0 to 8.0 over the stable balls. **It therefore passes through 7.03 for one value of m₀, which is
not evidence for anything.**

**At fixed spin there is no ladder [F].** Near the threshold one spin channel is a half-line problem 4(k−k_c)² + V. A neutral symmetric state has potentials that fall exponentially, or as 1/r³ from its magnetic moment, and these bind finitely many states. A log-periodic series at fixed spin needs V → −C/r²
with C > 1; its log-frequency is then √(C/4 − 1/4). An electric dipole moment would give this. No stable state found here has one.

![Conditions and ladder](../audit/2026-12-26-spectrum/figures/fig2_conditions.png)

# Part B. Observables

## 8. Spin and parity

A quantum of mode p has |K| = p, and parity is (reflection in the ring plane) × (−1)^K.

| Mode | Out-of-plane 2 | 3 | 4 | In-plane 2 | 3 | Stretch 1 |
|---|---|---|---|---|---|---|
| J^P of the lowest state | 2⁻ | 3⁺ | 4⁻ | 2⁺ | 3⁻ | 1⁻ |
| Decay to μμ through one photon | no | no | no | no | no | **yes** |
| Photon in the transition to the ground state | **M2** | **M3** | **M4** | **E2** | **E3** | E1 |

Windings n and −n are exchanged by charge conjugation, so both signs of C occur. Pairs of quanta can reach 1⁻, for example out-of-plane 2 + 3.

## 9. Electromagnetic coupling [A, F]

With minimal coupling, the displaced loop has the magnetic multipole moment |𝓜_pp| = 2πeI p R^p N_p |ζ_p|, with N_p² = (2p+1)!!/(4π(2p)!!). It does not vanish, so the transitions are allowed. For one quantum each,

Γ(M3)/Γ(M2) = **(72/7)(ω₂R/c)².**

The rates need e, c and ħ in field units, which the theory does not supply. Production in proton collisions is not described at all.

## 10. Which transformations are admissible

With one photon the pair spectrum is ∑|⟨f|J|i⟩|² at m² = (P_i − P_f)². **So only two kinds of mass appear: E_f of a spin-1 state, and E_i − E_f as the upper end of a transition [P, given one-photon exchange].** Pair thresholds can add weak cusps, but their masses contain 2E₀.

| Map | Allowed for p = 2, 3? | Ratio of features |
|---|---|---|
| Mass = E₀ + ħω | no, spin | below ω₃/ω₂ anyway |
| **Edge at ħω** (transition to the ground state) | **yes** | **ω₃/ω₂ → √6, β = 1/2** |
| Mass ∝ ω^β with other β, mass from H_γ, mass from a binding energy | no | |

**The edge map is the only one that turns the ratio √6 into a ratio of muon-pair masses.** It gives k = 2π/ln√6 = 7.0134 for the first two edges, but:

* The next intervals give k = 10.44 and 13.71. The edges are not a recurrence.
* The edges are smooth. Per unit of ln m the pairs follow (1 − m²/m_p²)^{p+1/2}. At log-frequency 7.01 only 11% of a sharp step is left for p = 2, and less for higher p.
* Only opposite-sign pairs are produced.

![Edges](../audit/2026-12-26-spectrum/figures/fig3_edges.png)

## 11. What is still missing

1. A relativistic medium with F as static energy. It must give X = 1 (section 5), a value of G²/τ, and c.
2. A rule that selects n. Neutral rings exist for every large n, and none is preferred.
3. Values of A, b, k_s, m₀, ħ and e in physical units.
4. A coupling to quarks, for production.
