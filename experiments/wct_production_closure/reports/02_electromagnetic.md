# 2. The ring's own electromagnetic field

Code: `loop_field.py` (proofs), `coupled_ring.py` (frozen solver), `coupled_ring_fixed.py` (repair), `charged_scan.py`, `closure_scan.py` (scores).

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

The tables below are the amended runs: h = 0.2, 0.16, 0.125 extrapolated in h², same predictions, same tolerances.

@@TABLES@@

