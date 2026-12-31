# 1. Production: what the action fixes and what it cannot

Code: `vertices.py`, `coupling_region.py`, `energy_bound.py`, `rates.py`. Algebra checked in `formal/ProductionClosure.lean`.

**Action** (unchanged from the previous study; F sets the scale, g is the hidden gauge coupling, c = s/g²):

L = −F²[|Dφ|² + |Dσ|² + m²|σ|²] − G²/(4g²) − (c/2)[(∂n·∂n)² − (∂ₘn·∂ₙn)²] − f²/4, with |φ|² + |σ|² = 1, Dφ = (∂ − iV)φ, Dσ = (∂ − iqea)σ.

## 1.1 Particles and vertices

There is no radial mode. In unitary gauge the action describes three things only:

| Quantum | Mass | Charge | Stable? |
|---|---|---|---|
| σ^± (the wave's own quantum) | m = √m₂ gF | q | yes: the lightest charged state |
| V (hidden vector) | √2 gF | 0 | odd under φ → φ*: never made singly, never mixes with the photon |
| photon | 0 | 0 | |

Vertices up to four fields are in [vertices.json](../../../audit/2026-12-31-production/theory/vertices.json). The photon couples to σ exactly as to a point scalar. The Compton amplitude is gauge invariant.

## 1.2 Selection rules

| Rule | Consequence |
|---|---|
| Ring number n is the degree of space → S³. It is exactly conserved, also with both gauge fields, because an abelian vacuum has degree 0. | Rings appear only as n together with −n. Threshold 2Mₙ. |
| Charge | σ only in pairs. Threshold 2m. |
| C | One photon makes only C-odd ring pairs: 0⁺⁺ with 1⁺⁻, or 1⁺⁻ with 2⁺⁺. Two ground states need two photons. |
| Parity, spin 1 | Ring pairs from one photon come in odd waves: rate ∝ velocity³ at threshold. |

A completion of the action with a radial field could break ring number. That is outside this action.

## 1.3 The charged quantum: an absolute rate

With α and Q the charge of the incoming particle, β the speed of σ:

- f f̄ → σ⁺σ⁻: **πα²q²Q²β³/(3s)**, a third of that for quarks, angular distribution sin²θ
- γγ → σ⁺σ⁻: **(2πα²q⁴/s)[β(2 − β²) − ½(1 − β⁴) ln((1+β)/(1−β))]**

Nothing is adjustable except the mass m. Corrections from the strong wave are at most s/(4πf)², f² = 2F².

This needs one assumption the action does not contain: **the phase of σ is electromagnetic, with integer charge q.** For q = 0 there is no electromagnetic production and no electromagnetic decay at all. For q ≠ 0 this rate comes with it. There is no third case.

## 1.4 A floor under every ring mass (proved)

**Theorem 1.** Without the photon, every configuration of ring number n obeys

E ≥ 12π² √(2s/(9s+2)) · |n| · F/g.

*Proof.* On S³ the volume form minus its gauge-covariant version is −½ curl V · j plus a divergence, with j = Im(σ*∇σ) and |j| ≤ |Dσ|. So 2π²|n| ≤ ∫(|λ₁λ₂λ₃| + ½|B||Dσ|), λᵢ the principal stretches. For any 0 < w < 1:

- (1−w)Σλᵢ² + sΣλᵢ²λⱼ² ≥ 6√(s(1−w)) |λ₁λ₂λ₃| (three squares)
- ½B² + w|Dσ|² ≥ √(2w) |B||Dσ| (one square)

At w = 9s/(9s+2) both carry the same weight. ∎ The form identity is checked symbolically, the inequalities in Lean.

At all 71 coupling points the thin ring's energy per turn lies above the floor; the closest is 1.34 times the floor. (At the five points with s = 0.1 large rings buckle, see [report 3](03_stability.md); the least ratios below come from s ≥ 0.3.)

**Theorem 2.** Let E_U be the energy where a tree partial wave reaches 1/2. If the hidden vector is lighter than E_U (otherwise the action does not describe it) and c = s/g² ≥ 1.03 × 10⁻³, then **2E(n) ≥ |n| E_U.**

*Proof.* m_V < E_U means g < E_U/(√2F). The floor falls with g, so take the largest g. Two single waves (I = J = 0 and I = J = 1) bound E_U from above in closed form. The result rises to one maximum and falls on the first branch, grows on the second, and is at least 1 at every end point. ∎

All rings of the scan have c ≥ 0.0188, where the floor gives 2E(n) ≥ 1.5 |n| E_U. The rings themselves lie higher: **2Mₙ ≥ 2.5 n E_U and Mₙ ≥ 3.55 n m** at the least point of the scan (a numerical minimum over 71 points, not a proof).

The photon lowers a ring by its magnetic self-energy: 0.7% at n = 10, x = 1.

## 1.5 Why the ring-pair rate does not follow (obstruction)

**Theorem 3.** Let κ be any real number and add

κ e/Λ² · ∂ᵘfᵤᵥ Jᵛ, J the conserved current of σ.

1. The term respects every symmetry of the action, its field content, its charge assignment and ring-number conservation.
2. By the photon's field equation it is a contact term κe²J²/Λ². For a static ring it only shifts U, q and B of the string by a relative amount of order ακ/(Λa)², a the ring's thickness. Every relation between levels, every degeneracy and every selection rule stays.
3. It multiplies every one-photon amplitude into states of the σ current at invariant mass squared s by (1 + κs/Λ²). For any target value there is a κ that produces it (`amplitude_is_free`).

Hence no function of the ring's static, spectral and soft radiative properties gives the pair rate. The leverage is large: at s = (2Mₙ)² ≥ (2.5 n E_U)² with Λ = E_U, κ = 0.01 already doubles the amplitude at n = 4, while the ring itself changes by less than 10⁻⁴.

**Could one insist on κ = 0?** Not consistently. The constraint |φ|² + |σ|² = 1 makes the scalar sector the two-flavour chiral Lagrangian with F_π² = 2F². There the charge radius of the charged scalar has a logarithmic divergence and needs exactly this counterterm (l₆ of [Gasser and Leutwyler](https://doi.org/10.1016/0003-4916(84)90242-2)): ⟨r²⟩ = (l̄₆ − 1)/(16π²F_π²) ([formula and measured value](https://arxiv.org/pdf/hep-ph/0405273)). So κ depends on the renormalisation scale: moving that scale by a factor e shifts the one-photon amplitude at ring threshold by s/(96π²f²) ≈ 0.4 n² times its leading value (s = 1, least threshold). Zero at one scale is not zero at another, and its value is a datum of the completion.

**Could the leading order be enough?** No. By Theorem 2 the pair threshold is above E_U. The series in s/(4πf)² has no small parameter there, and all higher operators count equally.

**What survives.** κ cancels between channels of the same current at the same s (`ratio_blind`). But those ratios need strong matrix elements above E_U, so only the statements that rest on symmetry survive: threshold, pairing n with −n, C, angular momentum, velocity³.

**Bounds without a form factor.** One photon or Z carries J = 1. Unitarity then limits all ring-pair channels together to

- unpolarised leptons: σ ≤ 6π/s
- quarks, after the colour average: σ ≤ 2π/(3s)

Folded with parton densities this gives the ceilings in [report 4](04_sensitivity.md). Two-photon production has no such ceiling, because every J contributes.

**Not claimed.** An exponential suppression of the pair rate is widely expected for solitons ([Demidov and Levkov](https://arxiv.org/abs/1103.0013), [Papageorgakis and Royston](https://arxiv.org/abs/1404.0016)). I do not have a proof for this action, so no number is given.

**Strong external fields** do not help. Uniform B lines up with a ring only at eB = 2n/R², which is about 46 m²/n at s = 1, m₂ = 0.1. For m above 0.5 TeV that is more than 10⁶ GeV² at n = 10. Heavy-ion fields reach a few GeV².

## 1.6 Production ledger

| Quantity | Status |
|---|---|
| Vertices, selection rules, thresholds in units of m | derived |
| f f̄, γγ → σ⁺σ⁻ | derived, absolute, given integer charge |
| Lower bound on 2Mₙ | proved against E_U; numerical against m |
| Upper bound on one-boson ring pairs | proved (unitarity), weak |
| Ring-pair rate | **cannot follow from the action** (Theorem 3) |
| γγ → ring pairs, upper bound | open |
| Mass scale F | free |
| Charge of σ | assumption, not in the action |
