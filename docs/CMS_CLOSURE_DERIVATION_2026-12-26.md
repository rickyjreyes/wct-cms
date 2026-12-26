# From the confinement functional to the CMS observable

This derivation follows the chain F[ψ] → γ → H_eff → λⱼ → Eⱼ → k. It stops at the first link that the theory does not supply.

Labels: **[P]** proved here; **[S]** checked by computer algebra (`symbolic.py`); **[F]** thin-ring expansion, confirmed numerically, without error bounds; **[N]** numerical;
**[A]** physical assumption. No measured particle property is used. Couplings in the examples are not fits.

## 0. What is taken over

| Source | Taken over |
|---|---|
| [LHC PR 14](https://github.com/rickyjreyes/LHC/pull/14), `first_principles/confinement_dynamics` | binding condition κᵣa₂² > 2β(a₄δᵣ²+κᵣ)², existence, wound states, divergence-free current, ring radius, bending coefficient B, stability, the ghost theorem |
| *Scale–Winding Geometry of Physical Spectra* | H_γ, Eq. 11, dilation theorem, k = 2πn/\|β ln(λ₂/λ₁)\|, Theorem 4 |
| *Rest Energy from Density-Weighted Loop Curvature* | locking rule ∂ₛφ = √(κ²+τ²) |
| `wct-pde`, projection-free rail | first-order Hamiltonian flow with conserved norm |
| *Geometry of Resonance*, dynamics inventory | gradient flow, wave equation, covariant action S004 and its ghosts |

The static results were recomputed with a separate spectral code (`filament.py`). It gives B = 379, 372 and 550 for three families of rings; the straight-tube calculation of PR 14 gives 381, 376 and 557. The vibration frequencies
of the 12-turn ring agree with that code within its grid error of about 4%.

Units: length 1/k_s with k_s² = a₂/2a₄, amplitude δᵣ, energy density a₄δᵣ²k_s⁴. Then

F = ∫(1 + A/(1+ρ))|Δψ|² − 2|∇ψ|² + (b/2)ρ²,  ρ = |ψ|²,  A = κᵣ/a₄δᵣ²,  b = 4βδᵣ²a₄/a₂².

## 1. The loop

The selected state is ψ = U(r,z)e^{inφ}, a tube bent into a circle of radius R ≈ nλ₀/2π. The length per turn λ₀ follows from zero net tension. Torsion is zero. This is PR 14 and is not repeated.

## 2. The effective operator, and why it is not H_γ

Let 𝓛 be the second variation of F − νM at the ring. Write a mode with p waves around the ring.

**Theorem 1 [P].** 𝓛 annihilates iψ₀ (phase), ∂ⱼψ₀ (shift) and the tilts of the ring. H_γ = −∂ₛ² + (2/3)(κ²+τ²) is bounded below by (2/3) min(κ²+τ²) > 0 and annihilates nothing. So H_γ is not the reduced form of 𝓛 on any sector that
contains the phase or the shape of the loop. The same holds for every positive potential.

*Proof.* F is invariant under phase, translation and rotation; differentiate the field equation along each symmetry. ∎

**The correct operator [F, S].** Four numbers of the straight tube fix the slow modes: S = ∫(∂ₓU)², the density μ and phase rate q, the stiffness B against bending, and K = q²∂²(e−νμ)/∂q² against stretching.

| Motion | Operator (kinetic weight taken out) | Eigenvalue on the ring |
|---|---|---|
| Out of the plane | (B/2S)(∂ₛ⁴ + κ²∂ₛ²) | **λ = B p²(p²−1) / 2S R⁴** |
| In the plane, bending | same with f″ in place of B | B″(p²−1)² / 2(S + μq²/p²)R⁴ |
| Stretching, coupled phase and radius | second order in ∂ₛ | (K/2R²)(1/S + p²/μq²) |
| Density | gapped | tends to a constant |

Curvature enters as κ²∂ₛ², not as a potential. The powers R⁻⁴, R⁻² and R⁰ occur together, so the dilation theorem of the manuscript does not hold for this spectrum: a ring cannot be
rescaled, because the theory has a length. The stretching formula agrees with the full second variation within 7% at n = 40 for A = 4; the largest error at n = 40 is 29%, for A = 1 and p = 5.

**The vector field of the manuscript [P, S].** The manuscript locks a matrix field to the frame, Φ = uQ. Put that field into the quadratic part of F. The gradient term gives H_γ with a **negative** sign, and the Laplacian term gives a new operator:

⟨F⟩ = ⟨u, [ (a₄ + κᵣ/δᵣ²) K_γ − a₂ H_γ ] u⟩,

K_γ = ∂ₛ⁴ − ∂ₛ(4σ²∂ₛ) + (2/3)(σ⁴ + κ′² + τ′²) − (4/3)(σ²)″,  σ² = κ² + τ².

On a unit circle H_γ = m² + 2/3 and K_γ = m⁴ + 4m² + 2/3, which is not H_γ². So H_γ alone is recovered only if the fourth-order term is dropped and the sign of the gradient term is reversed. Those two changes remove the
confinement.

## 3. Time

F contains no time derivative. The corpus holds these laws:

| Law | Conserved energy | Conserved norm | Oscillations | Relativistic |
|---|---|---|---|---|
| Gradient flow | no, it falls | only if imposed | none, pure decay | no |
| First order, iψₜ = δF/δψ* | yes | yes | yes | no |
| Wave equation with F as potential energy | yes | charge, not norm | yes | not with F |
| Covariant action S004 | unbounded below | charge | ghosts | formally |
| Eq. 11 of the manuscript | yes | no | of the amplitude only | in the added coordinate x |

**Eq. 11 is not the motion of the loop.** It describes an amplitude u(t,x,s) on a loop that is given and is present at every point x. A single confined ring has a position, and its modes move with it. Eq. 11 supplies one thing that can be
carried over: a kinetic term of second order.

**The general law [A].** With constant coefficients, at most two time derivatives, no mixed derivatives, a phase symmetry and F as static energy, the action is

L = ∫ τ|ψₜ|² + (ig/2)(ψ*ψₜ − ψψₜ*) − m₀²|ψ|² − F.  (1)

**Theorem 2 [P, S].** States ψ₀e^{−iΩt} are the stationary states of F with ν = τΩ² + gΩ − m₀². Small oscillations e^{∓iωt} obey

τω²x + Gωσ₃x = 𝓛x,  G = g + 2τΩ,  (2)

so the time law enters only through G²/τ. The charge is GM and the angular momentum is n times the charge. Energy, charge and momentum are conserved.

**Consequences.**

* *Shape and stability against p ≥ 1 do not depend on the law.* If 𝓛 > 0 on such a sector, all ω are real for every G [P].
* *Quantum normalization.* The canonical momentum gives charge = ħN. This makes M discrete if G ≠ 0. It does not fix ħ in units of the field.
* *Dispersion is not relativistic.* Free waves have τω² + gω = m₀² + (1+A)k⁴ − 2k², with a minimum at k² = 1/(1+A). No speed of light appears. PR 14 proves that no healthy Lorentz-invariant vacuum can have such a minimum, so
 a medium or a preferred time direction is required. The theory has no equation for it.
* *Inertia is not isotropic* **[P for G = 0].** A slowly moving neutral state has M_ij = 2τ∫Re ∂ᵢψ*∂ⱼψ. For the ring, M_across/M_along = ½(1 + μq²/S) = **2.6, 4.2 and 2.8** in the three examples. A relativistic rest energy requires 1. So the energy of the
 ring is not yet a rest mass.

**Neutral rings.** For G = 0 the charge vanishes and ν = −m₀². The norm is then no longer free: the vacuum gap selects it. This needs a state that is stable without the constraint on M.

**Theorem 3 [P].** If dν/dM < 0 along a family, its neutral states are unstable. *Proof.* ⟨∂_Mψ, 𝓛∂_Mψ⟩ = (dν/dM)⟨ψ, ∂_Mψ⟩ = ½dν/dM. ∎

The rings have dν/dM > 0. All computed modes of the 20-turn ring at A = 4 are positive for m₀² = 0.357 to 0.371 **[N]**, a range in which the empty state is also the lowest state (m₀² > 0.3556). The compact one-turn states of PR 14 that are stable have
m₀² ≈ 0.27 to 0.30, where the empty state is only metastable.

## 4. The factor n between the two mass rules

The rules are m = (ħ/c)⟨∂ₛφ⟩ and m = (ħ/c)⟨σ⟩.

**Theorem 4 [P].** Locking ∂ₛφ = σ on a closed curve with winding n requires ∮σ ds = 2πn. For a planar convex curve ∮κ ds = 2π. So locking and winding n are compatible on a planar convex loop only for n = 1. On a circle ⟨∂ₛφ⟩ = n⟨σ⟩ exactly.

The functional decides which quantity stays fixed. The tube energy depends on the phase rate at leading order, e(μ,q), and on curvature only at second order, ½Bκ². So **q is an intrinsic constant 2π/λ₀, and κ = q/n is a consequence**. The discrepancy is not
an ambiguity of the solution. The curvature rule applies to locked states, n = 1, and the general relation is ⟨∂ₛφ⟩ = n⟨σ⟩.

Neither is the energy. The energy of the ring is E₀ = F + m₀²M = n(G₀ + m₀²m) + O(1/n), which grows with n while ħq/c is constant. For n = 1 both rules agree with each other, but their relation to E₀ still involves ħ, c and the unknown units.

## 5. The spectrum, and where √6 comes from

**Theorem 5 [F, S].** For G = 0 the ring bends out of its plane with

**ωₚ = (D/R²) p√(p²−1),  D = √(B/2Sτ).**

The formula was not put in. It has the form of the vortex-ring law, but another origin: bending stiffness against sideways inertia, in a ring without net tension. D is computed, not chosen. In the limit of a large ring ω₃/ω₂ → √6 and ω₄/ω₃ → √(10/3).

| Turns n | 14 | 20 | 28 | 40 | limit from the last two | theory |
|---|---|---|---|---|---|---|
| ω₃/ω₂, A = 4, norm 998 | 2.188 | 2.292 | 2.360 | 2.404 | **2.447** | 2.449 |
| ω₃/ω₂, A = 1, norm 509 | | 2.158 | 2.262 | 2.344 | 2.426 | 2.449 |
| ω₄/ω₃, A = 4, norm 998 | 1.598 | 1.681 | 1.739 | 1.779 | 1.818 | 1.826 |

![Modes](../audit/2026-12-26-closure/figures/fig1_modes.png)

**With a net current** the momentum of the flow, P = Gμq per length, splits each mode: 2Sτω² ∓ 2Pωp/R = B p²(p²−1)/R⁴. Then

* the product of the two frequencies still follows p²(p²−1), so their geometric mean keeps the ratio √6;
* the slow mode tends to ω = B p(p²−1)/2PR³, ratio 4; the fast mode tends to ω = Pp/SτR, ratio 3/2.

![Time law](../audit/2026-12-26-closure/figures/fig2_time_law.png)

**So √6 is a real result of the field dynamics under two conditions:** a second-order time law, and no net current. The first is the unproved premise of section 3. A large ring is also needed, and finite rings lie below √6. No radius was chosen to match a measured number.

The sequence is not geometric (√6, then √(10/3), then √(5/2)), so it has no log-periodic continuation. Modes above ω² = m₀² − 1/(1+A) leave the ring as free waves, so the list is finite.

## 6. The observable

**Exponent.** x = Cλ^β with λ an eigenvalue of 𝓛: β = 1/2 for G = 0, β = 1 for the slow mode at large G. In between there is no power law. For mass, the mode adds to E₀ and β is not defined.

**What a mode energy is.** A state with one quantum has mass (E₀ + ħω)/c². Since E₀ > 0,

M₃/M₂ = (E₀ + ħω₃)/(E₀ + ħω₂) < ω₃/ω₂  **[P]**.

A confined classical state requires ħω ≪ E₀, and then the mass ratio is close to 1. In the 20-turn example it differs from 1 by 1.2 × 10⁻⁵ ħ, with ħ in units of the field action. A mass ratio of √6 needs E₀ = 0.

A transition ring* → ring + μ⁺μ⁻ can release at most ħω. It gives a continuous mass spectrum below an edge, not a peak at ħω.

**Selection rule.** The ring is unchanged by a rotation about its axis combined with a phase change, K = J_z − nQ/ħ. A quantum of mode p has K = ±p. A symmetric rotor with body component K has J ≥ |K| **[P, for semiclassical quantization of the
rotor, neutral states]**. One virtual photon or Z gives a muon pair of spin 1. Therefore:

* **p = 2 and p = 3 cannot decay to a muon pair through one photon.** These are the two modes that give √6.
* The first single quantum that can is stretching with p = 1. At n = 20 it is the only one well below the escape threshold (one more lies within 0.1% of it), so there is no ladder.
* States with several quanta are allowed if the values ±p add to 0 or 1 with the right reflection sign, for example out-of-plane 2 + 3. For 20 turns the lowest are at 0.019, 0.026, 0.032, 0.043 and 0.046: closely spaced, with no constant ratio.
* A state with nonzero charge cannot decay to muons at all, because the charge is conserved.

**Coupling.** The current of PR 14 has zero divergence, so it can be coupled to the electromagnetic field consistently. The action contains no such coupling and no quarks. Widths, amplitudes, phases and population weights are therefore undefined, not small.

## 7. The obstruction, stated exactly

The chain F → γ → 𝓛 → ω closes once the time law (1) is accepted. The next links do not follow from anything in the corpus:

1. **Time law.** The value of G²/τ moves ω₃/ω₂ anywhere from 3/2 to 4, that is k = 2π/ln(ω₃/ω₂) from 15.5 to 4.5. *Missing:* a dynamical, relativistic theory of the medium that has F as its static limit.
2. **Scale.** A, b, 1/k_s, the time unit, m₀² and ħ in field units have no independent source. Every choice of units is allowed, so no energy in GeV follows.
3. **Coupling.** No term links ψ to quarks or to the photon.
4. **Mode selection.** Even with 1 to 3 supplied, the modes with ratio √6 have the wrong spin for a single photon, and mode energies are not masses.

Points 1 to 3 are missing premises. **Point 4 is a result:** within this theory the ratio √6 cannot be the origin of a dimuon mass recurrence by single-photon decay of a ring state. It relies on the axisymmetric ring being the relevant state. It says nothing against the general mathematical framework.
