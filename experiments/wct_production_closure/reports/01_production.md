# 1. Production: what the action fixes and what it cannot

Code: `vertices.py`, `coupling_region.py`, `energy_bound.py`, `rates.py`; independent checks in `production_checks.py`, `cutoff_window.py`, `applicability.py`. Algebra checked in `formal/ProductionClosure.lean`.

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

Nothing is adjustable except the mass m, **at leading order in s/E_U²**. The term of Theorem 3 below also acts here: it changes the amplitude by s⟨r²⟩/6, with ⟨r²⟩ = (l̄₆ − 1)/(32π²F²). At pair threshold that is 1% to 16% for E_U = 4m and 4% to 64% for E_U = 2m (l̄₆ − 1 between 1 and 15; 15 is the value in QCD). So the rate is a prediction only well below E_U ([section 1.7](#17-what-can-be-calculated-below-the-cutoff)).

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

If large rings are to be stable, s must be at least 0.18 ([report 3](03_stability.md)). Together with m_V < E_U this forces c ≥ 0.0063, so Theorem 2 always applies there, with the slightly better factor 2E(n) ≥ 1.13 |n| E_U.

### Proved bound and sampled minimum are different things

| Statement | Kind |
|---|---|
| 2Mₙ ≥ n E_U | **proof**, photon off |
| Mₙ > n m/2, because m < E_U | **proof**; this is all that is proved against m |
| 2Mₙ ≥ 2.5 n E_U | least value over 66 couplings with B > 0 |
| Mₙ ≥ 3.55 n m | least value over the same 66 couplings, at s = 1.8, m₂ = 0.9, g = 6.3 |

The number 3.55 is **not a universal lower bound**. Three reasons:

1. It is the minimum of a grid. The function is smooth near it (neighbours give 3.62 and 3.62), so a finer grid changes little, but nothing is proved between or beyond the points.
2. It depends on the convention for the cutoff. With the partial wave at 1/4 instead of 1/2 it is 7.1; at 1 it is 1.8.
3. At that point quantum corrections to a classical ring mass are of order (E_U/4πf)² ≈ 25 to 35%.

The photon lowers a ring by its magnetic self-energy: 0.7% at n = 10, x = 1.

## 1.5 Why the ring-pair rate does not follow (obstruction)

**Theorem 3.** Let κ be any real number and add

κ e/Λ² · ∂ᵘfᵤᵥ Jᵛ, J the conserved current of σ.

1. The term respects every symmetry of the action, its field content, its charge assignment and ring-number conservation.
2. By the photon's field equation it is a contact term κe²J²/Λ². For a static ring it only shifts U, q and B of the string by a relative amount of order ακ/(Λa)², a the ring's thickness. Every relation between levels, every degeneracy and every selection rule stays.
3. It multiplies every one-photon amplitude into states of the σ current at invariant mass squared s by (1 + κs/Λ²). For any target value there is a κ that produces it (`amplitude_is_free`).

Hence no function of the ring's static, spectral and soft radiative properties gives the pair rate. The leverage is large: with the sampled 2Mₙ ≥ 2.5 n E_U and Λ = E_U, κ = 0.01 already doubles the amplitude at n = 4, while the ring itself changes by less than 10⁻⁴.

**Could one insist on κ = 0?** Not consistently. The constraint |φ|² + |σ|² = 1 makes the scalar sector the two-flavour chiral Lagrangian with F_π² = 2F². There the charge radius of the charged scalar has a logarithmic divergence and needs exactly this counterterm (l₆ of [Gasser and Leutwyler](https://doi.org/10.1016/0003-4916(84)90242-2)): ⟨r²⟩ = (l̄₆ − 1)/(16π²F_π²) ([formula and measured value](https://arxiv.org/pdf/hep-ph/0405273)). So κ depends on the renormalisation scale: moving that scale by a factor e shifts the one-photon amplitude at ring threshold by s/(96π²f²) ≈ 0.4 n² times its leading value (s = 1, least threshold). Zero at one scale is not zero at another, and its value is a datum of the completion.

**Could the leading order be enough?** No. By Theorem 2 the pair threshold is above E_U. The series in s/(4πf)² has no small parameter there, and all higher operators count equally.

**What survives.** κ cancels between channels of the same current at the same s (`ratio_blind`). But those ratios need strong matrix elements above E_U, so only the statements that rest on symmetry survive: threshold, pairing n with −n, C, angular momentum, velocity³.

**Bounds without a form factor.** One photon or Z carries J = 1. Unitarity then limits all ring-pair channels together to

- unpolarised leptons: σ ≤ 6π/s
- quarks, after the colour average: σ ≤ 2π/(3s)

Folded with parton densities this gives the ceilings in [report 4](04_sensitivity.md). Two-photon production has no such ceiling, because every J contributes.

**Not claimed.** An exponential suppression of the pair rate is widely expected for solitons ([Demidov and Levkov](https://arxiv.org/abs/1103.0013), [Papageorgakis and Royston](https://arxiv.org/abs/1404.0016)). I do not have a proof for this action, so no number is given.

**Strong external fields** do not help. Uniform B lines up with a ring only at eB = 2n/R², which is about 46 m²/n at s = 1, m₂ = 0.1. For m above 0.5 TeV that is more than 10⁶ GeV² at n = 10. Heavy-ion fields reach a few GeV².

## 1.6 Independent checks

`production_checks.py` shares no formula with `vertices.py` or `rates.py`.

| Checked | How | Result |
|---|---|---|
| f f̄ → σ⁺σ⁻ with photon and Z | explicit spinors, both helicities, numerical angle integral | agrees to 10⁻¹² for e and quarks |
| γγ → σ⁺σ⁻ | sum over polarisation vectors | agrees to 10⁻¹² |
| Compton gauge invariance | ε → k in either photon, 50 random kinematics | amplitude vanishes to 7 × 10⁻¹⁵ |
| Cutoff E_U | four plane waves put into the Lagrangian, projected on five partial waves | agrees to 10⁻¹² at four values of c |
| Mass neglected in E_U | σ⁺σ⁻ → σ⁺σ⁻ with m kept | that channel's cutoff moves up by 0.2% (light) to 29% (m near E_U): neglecting m is the cautious choice |
| Hadronic rate | [official slepton cross-sections](https://twiki.cern.ch/twiki/bin/view/LHCPhysics/SUSYCrossSections13TeVslepslep), right-handed, 13 TeV, NLO+NLL | official/leading order = 0.97 to 1.04 (CT18LO) and 0.98 to 1.12 (CT14lo) for 100 to 600 GeV |

The last line corrects a frozen input. Protocol G assumed K = 1.2 ± 15%. With these densities the right factor is **1.02**. The frozen numbers stay; [report 4](04_sensitivity.md) gives both.

## 1.7 What can be calculated below the cutoff

Let E_U = k·m. A pair of quanta has at least 2m. What is left below the cutoff:

| E_U/m | share of the 13 TeV rate with pair mass below E_U (m = 0.51 TeV) | proved 2Mₙ/(n m) | sampled 2Mₙ/(n m) |
|---|---|---|---|
| 1.5 (point of the 3.55) | 0 | 1.5 | 7.1 |
| 2 | 0 | 2 | 7.8 |
| 2.5 | 25% | 2.5 | 8.5 |
| 3 | 58% | 3 | 10.0 |
| 4 | 89% | 4 | 13.2 |
| 5 | 97% | 5 | 15.0 |
| 6 | 99% | 6 | 19.0 |

| Prediction | Calculable? |
|---|---|
| σ⁺σ⁻ rate at pair masses well below E_U | **yes**, if E_U is at least about 4m |
| σ⁺σ⁻ rate if E_U < 2m | **no**: the pair threshold itself lies above the cutoff. This includes the coupling where Mₙ/(n m) = 3.55 |
| Level energies and photon widths of a ring | yes, they lie far below E_U; the ring mass enters with the quantum error above |
| Threshold 2Mₙ | bound yes, value to about 30% |
| Ring-pair rate, at any energy | **no** (Theorems 2 and 3) |
| Unitarity ceilings | true for any completion, but no prediction of this action |

No rate in this study is continued above E_U.

## 1.8 Production ledger

| Quantity | Status |
|---|---|
| Vertices, selection rules, thresholds in units of m | derived |
| f f̄, γγ → σ⁺σ⁻ | derived, absolute at leading order, given integer charge and E_U ≳ 4m |
| Lower bound on 2Mₙ | proved: n E_U. Sampled: 2.5 n E_U, 7.1 n m |
| Upper bound on one-boson ring pairs | proved (unitarity), weak |
| Ring-pair rate | **cannot follow from the action** (Theorem 3) |
| γγ → ring pairs, upper bound | open |
| Mass scale F | free |
| Charge of σ | assumption, not in the action |
