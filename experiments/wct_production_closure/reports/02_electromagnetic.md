# 2. The ring's own electromagnetic field

Code: `loop_field.py` (proofs), `loop_modes.py` (third derivation), `coupled_ring.py` (frozen solver), `coupled_ring_fixed.py` (repair), `charged_scan.py`, `closure_scan.py` and `refined.py` (scores), `solver_checks.py`.

## 2.1 Closed forms, now proved for every p

A neutral ring carries a current I. With p waves on it, S_p = 1 + 1/3 + … + 1/(2p−1), x = I²R²/(4πB) and y = I²R/(2M):

E² = (B/UR⁴) · (a_p + b_p x)/(1 + y k_p)

| | out of the plane | in the plane |
|---|---|---|
| a_p | p²(p²−1) | p²(p²−1)²/(p²+1) |
| b_p | F_p = (2p² − 3/2)S_p − p²/2 | p²G_p/(p²+1), G_p = (2p² − 1/2)S_p − p²/2 − 1 |
| k_p | 12p²/(4p²−1) − 2S_p | [3p² − 1 − 2p²S_p]/(p²+1) |

**How it is proved.**

1. The curve is described by its unit tangent. Its length is then fixed to second order, and the thickness of the ring drops out.
2. The mean over the base point is taken by hand. What is left is one integral over the angle between two points.
3. With p a symbol, that integrand equals an exact derivative plus three elementary terms. Their integrals are 2S_p, 2 and −2/(4p²−1).
4. The same steps with a moving ring give the field's inertia: retardation, the electric field of moving charge, and the change of current that charge conservation demands.

**Checks.** All logarithms of the thickness cancel. Moving the ring rigidly costs nothing (F₁ = G₁ = 0) and carries exactly the rest mass M, field included. Double sums over displaced loops of thickness 0.08, 0.04 and 0.02 converge to every value for p ≤ 5.

**Third derivation, no shared code** (`loop_modes.py`, [data](../../../audit/2026-12-31-production/theory/loop_modes.json)). 1/r, 1/r³ and 1/r⁵ are expanded in Fourier modes on the circle; the coefficients are Legendre functions. For p = 1 to 10 all four forms agree to 10⁻¹³. The same sum gives zero static cost for a shift in the plane and for a tilt, zero for a shift along the axis, and an inertia equal to the rest mass for both shifts.

**What changed.** G_p had been read off five numbers in the previous study. It is now a theorem. k_p had been unknown and was the largest theory error there. It is small: y/x = B/(UR²), 0.3% at n = 10.

## 2.2 Coefficient ledger

| level | a | b | k |
|---|---|---|---|
| 2⁻ | 12 | 20/3 | 8/15 |
| 2⁺ | 36/5 | 28/5 | 1/15 |
| 3⁺ | 72 | 104/5 | 2/105 |
| 3⁻ | 288/5 | 96/5 | −4/25 |
| 4⁻ | 240 | 4528/105 | −32/105 |
| 4⁺ | 3600/17 | 3504/85 | −41/105 |
| 5⁺ | 600 | 23368/315 | −1886/3465 |
| 5⁻ | 7200/13 | 6560/91 | −484/819 |

## 2.3 The level curve becomes linear relations

The one-parameter curve of the previous study survives, with every coefficient proved. Because E² is linear in two unknowns, two levels fix them and all others follow:

- **5E²(3⁺) = 66E²(2⁻) − 60E²(2⁺)**
- **5E²(3⁻) = 48E²(2⁻) − 40E²(2⁺)**
- E²(4⁻) = (1884/35)E²(2⁻) − (1184/21)E²(2⁺)
- E²(4⁺) = (3936/85)E²(2⁻) − (812/17)E²(2⁺)
- E²(5⁺) = (15454/105)E²(2⁻) − (10204/63)E²(2⁺)
- E²(5⁻) = (12240/91)E²(2⁻) − (13400/91)E²(2⁺)

No coupling, mass, winding number or charge enters. Corrections are of order 1/n². The relations hold for any thin neutral ring without tension that carries a current. They say "ring", not "this theory".

## 2.4 The coupled field equations

**Method.** Linearised equations of all ten fields on the relaxed ring, photon included. Gauge potentials sit on the links, so the energy is exactly invariant under both gauge groups. The mesh is graded and reaches six ring radii. Both Gauss laws are imposed by adding their squares. This is the second implementation; it shares no operator code with the first (`healthy_modes.py`).

**Three problems, all kept on record.**

- The frozen solver missed one face on the axis. With charge it never converged ([Amendment 1](PROTOCOL_G_AMENDMENT_1.md)).
- At the frozen mesh h = 0.2, G1 and G2 **fail** ([Amendment 2](PROTOCOL_G_AMENDMENT_2.md)). The mesh pins large rings, and some modes were standing light waves of the box.

- Under Amendment 2 as written, G2 still **fails without charge** (+0.024 and +0.021, tolerance 0.02): at 20 turns the coarsest mesh is too coarse to extrapolate from ([Amendment 3](PROTOCOL_G_AMENDMENT_3.md)).

### Is the solver itself right?

**Two implementations, no charge**, ten turns, ω² in units of 10⁻³ (gF)², both extrapolated from h = 0.16, 0.125 and 0.1:

| level | first solver, wall at 9 | second solver | ratio | ratio with the first solver's wall at 6 |
|---|---|---|---|---|
| 2⁺ | 0.5318 | 0.5319 | 0.9999 | 0.9902 |
| 2⁻ | 0.8713 | 0.8714 | 0.9999 | 0.9986 |
| 3⁻ | 4.0399 | 4.0402 | 0.9999 | 0.9955 |
| 3⁺ | 4.9585 | 4.9588 | 0.9999 | 0.9987 |

The softest level feels a wall that is too close; that was the whole 1% difference seen at first.

**With charge** there is no second solver. Three checks replace it, for ten turns at x = 1 (h = 0.2 and 0.16) and x = 3 (h = 0.16):

- **No level is missed.** The signs of the pivots count the eigenvalues in a window of ±3% around each level. The count always equals the number listed. None lies below zero.
- **The gauge condition is harmless.** Four times its weight moves no level by more than 2 × 10⁻¹¹ of itself.
- **No level is a gauge artefact.** The violation of both Gauss laws stays below 3 × 10⁻¹⁰.

### Amended runs

The tables below are the amended runs: h = 0.2, 0.16, 0.125 extrapolated in h², same predictions, same tolerances.

### Shift of ω² when the charge is switched on, divided by the formula (G1b)

| x | level | n = 10 | n = 14 | n = 20 | n → ∞ | tolerance 5% |
|---|---|---|---|---|---|---|
| 1 | 2⁺ | 0.939 | 0.968 | 0.983 | **0.997** | pass |
| 1 | 2⁻ | 0.919 | 0.959 | 0.981 | **1.002** | pass |
| 1 | 3⁻ | 0.888 | 0.940 | 0.970 | **0.996** | pass |
| 1 | 3⁺ | 0.870 | 0.931 | 0.966 | **0.998** | pass |
| 3 | 2⁺ | 0.912 | 0.952 | 0.974 | **0.995** | pass |
| 3 | 2⁻ | 0.891 | 0.943 | 0.973 | **0.999** | pass |
| 3 | 3⁻ | 0.864 | 0.926 | 0.962 | **0.993** | pass |
| 3 | 3⁺ | 0.846 | 0.917 | 0.959 | **0.995** | pass |

### Shift of level ratios, divided by the formula (G1, frozen test on amended runs)

| x | ratio to 2⁺ | n = 10 | n = 14 | n = 20 | n → ∞ | tolerance 5% |
|---|---|---|---|---|---|---|
| 1 | 2⁻ | 0.992 | 0.982 | 0.898 | **0.892** | **fail** |
| 1 | 3⁻ | 0.982 | 0.981 | 0.946 | **0.944** | **fail** |
| 1 | 3⁺ | 0.984 | 0.981 | 0.947 | **0.945** | **fail** |
| 3 | 2⁻ | 0.993 | 0.983 | 0.904 | **0.898** | **fail** |
| 3 | 3⁻ | 0.976 | 0.978 | 0.950 | **0.951** | pass |
| 3 | 3⁺ | 0.977 | 0.979 | 0.951 | **0.951** | pass |

### Misfit of the two relations (G2)

| x | relation for | n = 10 | n = 14 | n = 20 | n → ∞ | below 0.02 | change with charge at n = 14 |
|---|---|---|---|---|---|---|---|
| 0 | 3⁺ | -0.0333 | -0.0186 | +0.0157 | **+0.0236** | **fail** |  |
| 0 | 3⁻ | -0.0183 | -0.0114 | +0.0175 | **+0.0214** | **fail** |  |
| 1 | 3⁺ | -0.0220 | -0.0136 | +0.0096 | **+0.0142** | pass | +0.0050, pass |
| 1 | 3⁻ | -0.0094 | -0.0075 | +0.0109 | **+0.0121** | pass | +0.0039, pass |
| 3 | 3⁺ | -0.0076 | -0.0072 | +0.0039 | **+0.0042** | pass | +0.0114, pass |
| 3 | 3⁻ | +0.0018 | -0.0027 | +0.0049 | **+0.0027** | pass | +0.0087, pass |

Without charge, meshes 0.16, 0.125 and 0.1 (Amendment 3):

| relation for | n = 10 | n = 14 | n = 20 | n → ∞ | below 0.02 |
|---|---|---|---|---|---|
| 3⁺ | -0.0324 | -0.0180 | -0.0099 | **-0.0025** | pass |
| 3⁻ | -0.0173 | -0.0105 | -0.0065 | **-0.0030** | pass |

### Symmetries (G3): ω² relative to ω²(2⁺) at n = 10, x = 1

| motion | h → 0 | below 2% |
|---|---|---|
| shift along the axis | -0.02% | pass |
| phase rotation | +0.14% | pass |
| tilt | +0.05% | pass |
| shift in the plane | +0.06% | pass |

### Other couplings (G4): s = 1, m₂ = 1, x = 1

| ratio to 2⁺ | n = 10 | n = 14 | n → ∞ | tolerance 10% |
|---|---|---|---|---|
| 2⁻ | 1.015 | 0.991 | **0.965** | pass |
| 3⁻ | 0.982 | 0.977 | **0.972** | pass |
| 3⁺ | 0.988 | 0.981 | **0.974** | pass |

Moving the outer wall from 6 to 9 ring radii, and to 4 at x = 3, changes ω² by at most 0.45%.

### How good is "about 1% or better"?

- **In the limit of large n it holds.** Amended runs give 0.993 to 1.002 for the eight shifts, the refined rule 0.996 to 1.008.
- **At finite n it does not.** The shift is 6 to 15% smaller than the formula at 10 turns and 1 to 4% smaller at 20. These are corrections of order 1/n², and the relations of section 2.3 carry them too.
- The error of the limit is about 1%: that is how far the two rules differ.

Frozen, amended, refined and holdout scores are listed side by side in [report 6](06_scorecard.md).
