# 3. Stability and lifetimes

Code: `sectors.py`, `ring3d.c`, `ring3d.py`, `stability.py`, `stability_verdicts.py`, `scales.py`. Scores: [stability.json](../../../audit/2026-12-31-production/verdicts/stability.json).

## 3.1 Four different statements

| Kind | Meaning | What we have |
|---|---|---|
| Spectral | no growing linear mode | shown on the mesh for every angular sector |
| Orbital | small disturbances stay small for ever | follows on the mesh from a strict energy minimum and energy conservation |
| Nonlinear | finite disturbances do not destroy it | observed in evolution, for the sizes and times tried |
| Absolute | no state of the same ring number has less energy | not proved; no lower state found |

## 3.2 Every angular sector, not only three waves

The second variation of the energy at ring angle number p is a polynomial, Q(p) = A + pB + p²C with C ≥ 0. So

Q(p) = Q(p₀) + (p − p₀)(B + 2p₀C) + (p − p₀)²C.

If B + 2p₀C ≥ 0 and Q(p₀) ≥ 0, then **Q(p) ≥ 0 for all p ≥ p₀** (`higher_sectors` in Lean). It remains to check p < p₀ one by one. Negative directions are counted by the signs of the pivots of a symmetric elimination (Sylvester's law), so none can be missed.

| ring | reflection | all p ≥ p₀ covered from | sectors counted | negative directions | verdict (G5) |
|---|---|---|---|---|---|
| 6 turns, no charge | even | 48 | 0 to 48 | 0 | pass |
| 6 turns, no charge | odd | 48 | 0 to 48 | 0 | pass |
| 10 turns, no charge | even | 64 | 0 to 64 | 0 | pass |
| 10 turns, no charge | odd | 64 | 0 to 64 | 0 | pass |
| 6 turns, charge, x = 1 | even | 96 | 0 to 96 | 0 | pass |
| 6 turns, charge, x = 1 | odd | 96 | 0 to 96 | 0 | pass |
| 10 turns, charge, x = 1 | even | 192 | 0 to 192 | 0 | pass |
| 10 turns, charge, x = 1 | odd | 192 | 0 to 192 | 0 | pass |

The only modes at zero are the symmetries: two gauge rotations, shifts and tilts. In sectors 0 and 1 the mesh moves them off zero by 10⁻⁴ or less, so "below −0.002" is counted there.

This is a statement about the mesh. In a finite-dimensional system a strict minimum up to symmetries is orbitally stable (Lagrange and Dirichlet). For the continuum it is strong evidence, not a proof.

### Other couplings

| n | s, m₂ | B | mesh | sectors counted | negative directions, even | odd |
|---|---|---|---|---|---|---|
| 10 | 0.1, 0.1 | -0.83 | 0.125 | 0 to 64 | p = 3, 4, 5, 6 | p = 3, 4, 5, 6 |
| 6 | 0.3, 0.1 | +0.60 | 0.2 | 0 to 48 | p = 1, 2 | none |
| 6 | 0.3, 0.1 | +0.60 | 0.125 | 0 to 64 | p = 2 | none |
| 10 | 0.3, 0.1 | +0.60 | 0.1 | 0 to 96 | p = 2 | none |
| 6 | 0.3, 0.1 | +0.60 | 0.1 | 0 to 96 | none | – |
| 10 | 0.3, 0.1 | +0.60 | 0.075 | 0 to 128 | none | – |
| 6 | 1, 1 | +3.91 | 0.2 | 0 to 48 | none | none |
| 10 | 1, 10 | +3.56 | 0.1 | 0 to 96 | none | none |
| 6 | 1.8, 0.9 | +6.30 | 0.2 | 0 to 64 | none | none |
| 6 | 3, 0.1 | +8.79 | 0.25 | 0 to 64 | none | none |
| 10 | 3, 3 | +7.95 | 0.2 | 0 to 96 | none | none |
| 10 | 10, 0.1 | +21.32 | 0.2 | 0 to 192 | none | none |

At s = 0.3 the rings with six and ten turns have one or two negative directions on coarser meshes and none on the finest. They are stable in the limit of a fine mesh; a coarse mesh softens the oval 2⁺. For ten turns I had predicted none already at h = 0.1. That prediction failed and is recorded in [Amendment 5](PROTOCOL_G_AMENDMENT_5.md). At s = 0.1 the ten-turn ring is unstable, as the negative bending stiffness demands. The count finds negative directions with three to six waves in both planes. **It missed two waves:** on finer meshes they are negative too (section 3.3), and the mesh of 0.125 had hidden them.

So a count on one mesh can err both ways. At every coupling in the table with B > 0, the levels with two, three and four waves were therefore also solved on three meshes. **All extrapolate to positive values, by more than their errors.**

## 3.3 Where rings buckle: the admissible region

A large ring needs positive bending stiffness B. Its levels are a_p·B/(UR⁴). I located B = 0 for all nine m₂ of the scan and checked each root on a finer mesh (it moves by less than 3 × 10⁻⁵ in s; [data](../../../audit/2026-12-31-production/theory/stiffness_boundary.json), `stiffness_boundary.py`):

| m₂ | 0.001 | 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 | 10 | 30 |
|---|---|---|---|---|---|---|---|---|---|
| s₀, where B = 0 | 0.2047 | 0.2045 | 0.2042 | 0.2030 | 0.2002 | 0.1935 | 0.1849 | 0.1797 | 0.1859 |

Two things follow for B < 0:

- The ring at rest is a saddle.
- Splitting releases energy at large n: Mₙ ≈ nK₀ + πBq₀/n, so with B < 0 smaller rings are lighter per turn.

**Finite rings.** Corrections of order 1/n² shift the boundary. These are the levels of solved rings, extrapolated from three meshes (`boundary_rings.py`):

| n | m₂ | rings are stable for s above | first level to go |
|---|---|---|---|
| 4 | 0.1 | 0.255 ± 0.003 | 2⁺ |
| 6 | 0.1 | 0.268 ± 0.006 | 2⁺ |
| 10 | 0.1 | 0.237 ± 0.002 | 2⁺ |
| 10 | 1 | 0.226 ± 0.003 | 2⁺ |
| 10 | 10 | 0.222 ± 0.007 | 2⁺ |
| 20 | 0.1 | 0.199 ± 0.004 | 3⁻ |
| ∞ | 0.1 | 0.203 | all at once |
| ∞ | 1 | 0.194 | all at once |
| ∞ | 10 | 0.180 | all at once |

Up to ten turns the first level to go is the oval 2⁺; at 20 turns all go together within the errors. Rings with four to ten turns need a larger s than large rings. Interpolated in s; the errors cover the extrapolation in the mesh and the interpolation.

<details><summary>All levels, ω² in units of 10⁻³ (gF)²; negative means the ring buckles</summary>

Above 1000·min(m₂, 2) a level lies in the continuum of free quanta. Its value then depends on the box, only the sign counts.

| n | m₂ | s | B | 2⁺ | 2⁻ | 3⁺ | 3⁻ | 4⁺ | 4⁻ |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.1 | 0.2 | -0.021 | −33.26 ± 0.54 | +36.55 ± 0.38 | +205.18 ± 6.10 | +155.84 ± 0.83 | +103.74 ± 0.29 | +144.36 ± 4.59 |
| 4 | 0.1 | 0.25 | +0.304 | −2.08 ± 0.35 | +48.82 ± 0.24 | +194.81 ± 9.28 | +150.28 ± 3.11 | +103.76 ± 0.55 | +140.63 ± 5.30 |
| 4 | 0.1 | 0.3 | +0.597 | +12.55 ± 0.24 | +51.79 ± 0.16 | +189.02 ± 7.32 | +147.58 ± 1.76 | +103.91 ± 0.47 | +137.65 ± 5.08 |
| 4 | 0.1 | 0.35 | +0.866 | +19.60 ± 0.17 | +51.17 ± 0.11 | +184.07 ± 6.84 | +144.71 ± 1.56 | +104.00 ± 0.48 | +135.66 ± 4.91 |
| 4 | 0.1 | 0.4 | +1.117 | +22.88 ± 0.11 | +49.14 ± 0.08 | +181.95 ± 4.64 | +143.90 ± 0.12 | +104.27 ± 0.33 | +134.16 ± 4.78 |
| 4 | 0.1 | 0.5 | +1.578 | +24.50 ± 0.07 | +44.06 ± 0.04 | +165.82 ± 1.91 | +136.23 ± 2.39 | +103.53 ± 0.23 | +126.29 ± 0.88 |
| 4 | 0.1 | 0.6 | +1.998 | +23.57 ± 0.00 | +39.22 ± 0.01 | +162.21 ± 0.04 | +132.71 ± 3.09 | +103.87 ± 0.11 | +127.45 ± 4.24 |
| 6 | 0.1 | 0.15 | -0.390 | −41.51 ± 0.38 | −19.46 ± 0.36 | +20.80 ± 0.64 | −46.13 ± 0.79 | +148.86 ± 1.05 | +244.85 ± 0.57 |
| 6 | 0.1 | 0.2 | -0.021 | −12.99 ± 0.21 | +1.38 ± 0.21 | +60.73 ± 0.35 | +18.91 ± 0.44 | +192.90 ± 0.38 | +252.74 ± 0.70 |
| 6 | 0.1 | 0.25 | +0.304 | −2.23 ± 0.02 | +8.19 ± 0.02 | +70.19 ± 0.03 | +41.09 ± 0.04 | +194.05 ± 1.03 | +237.58 ± 0.99 |
| 6 | 0.1 | 0.3 | +0.597 | +2.49 ± 0.01 | +10.64 ± 0.01 | +70.54 ± 0.02 | +48.78 ± 0.02 | +184.74 ± 0.20 | +218.98 ± 0.18 |
| 6 | 0.1 | 0.4 | +1.117 | +5.53 ± 0.05 | +11.25 ± 0.05 | +63.78 ± 0.05 | +49.61 ± 0.07 | +164.37 ± 0.66 | +185.40 ± 0.03 |
| 6 | 0.1 | 1 | +3.442 | +3.84 ± 0.00 | +6.13 ± 0.00 | +32.36 ± 0.01 | +27.29 ± 0.01 | +85.50 ± 0.08 | +91.15 ± 0.03 |
| 6 | 0.1 | 3 | +8.788 | +1.43 ± 0.00 | +2.30 ± 0.00 | +12.32 ± 0.00 | +10.27 ± 0.00 | +32.99 ± 0.00 | +35.76 ± 0.00 |
| 6 | 0.9 | 1.8 | +6.300 | +4.20 ± 0.00 | +6.78 ± 0.00 | +35.97 ± 0.01 | +29.80 ± 0.01 | +95.27 ± 0.02 | +103.83 ± 0.02 |
| 6 | 1 | 1 | +3.905 | +6.56 ± 0.00 | +10.79 ± 0.00 | +57.18 ± 0.01 | +46.88 ± 0.01 | +150.24 ± 0.04 | +164.78 ± 0.04 |
| 10 | 0.1 | 0.1 | -0.828 | −21.95 ± 0.24 | −20.70 ± 0.26 | −69.06 ± 0.60 | −82.54 ± 0.62 | −143.27 ± 1.04 | −110.93 ± 0.98 |
| 10 | 0.1 | 0.12 | -0.643 | −12.14 ± 0.17 | −11.04 ± 0.18 | −35.39 ± 0.42 | −45.26 ± 0.43 | −71.68 ± 0.73 | −48.04 ± 0.68 |
| 10 | 0.1 | 0.15 | -0.390 | −5.20 ± 0.11 | −4.21 ± 0.12 | −10.95 ± 0.27 | −17.79 ± 0.28 | −18.37 ± 0.47 | −2.28 ± 0.44 |
| 10 | 0.1 | 0.19 | -0.091 | −1.51 ± 0.07 | −0.57 ± 0.08 | +2.28 ± 0.17 | −2.54 ± 0.17 | +11.16 ± 0.29 | +22.01 ± 0.27 |
| 10 | 0.1 | 0.22 | +0.113 | −0.41 ± 0.01 | +0.48 ± 0.01 | +6.25 ± 0.02 | +2.28 ± 0.02 | +20.25 ± 0.03 | +28.87 ± 0.03 |
| 10 | 0.1 | 0.25 | +0.304 | +0.22 ± 0.01 | +1.09 ± 0.01 | +8.36 ± 0.01 | +4.96 ± 0.01 | +24.94 ± 0.02 | +32.06 ± 0.02 |
| 10 | 0.1 | 0.3 | +0.597 | +0.71 ± 0.00 | +1.51 ± 0.01 | +9.67 ± 0.01 | +6.88 ± 0.01 | +27.66 ± 0.02 | +33.18 ± 0.01 |
| 10 | 0.1 | 1 | +3.442 | +0.53 ± 0.00 | +0.87 ± 0.00 | +4.96 ± 0.00 | +4.04 ± 0.00 | +13.89 ± 0.00 | +15.43 ± 0.00 |
| 10 | 0.1 | 10 | +21.322 | +0.07 ± 0.00 | +0.11 ± 0.00 | +0.62 ± 0.00 | +0.50 ± 0.00 | +1.75 ± 0.00 | +1.97 ± 0.00 |
| 10 | 1 | 0.17 | -0.184 | −3.06 ± 0.10 | −1.65 ± 0.11 | +0.43 ± 0.25 | −6.81 ± 0.25 | +9.71 ± 0.43 | +25.99 ± 0.40 |
| 10 | 1 | 0.2 | +0.049 | −0.98 ± 0.08 | +0.37 ± 0.09 | +7.73 ± 0.19 | +1.73 ± 0.19 | +25.94 ± 0.32 | +39.02 ± 0.30 |
| 10 | 1 | 0.23 | +0.267 | +0.11 ± 0.06 | +1.42 ± 0.07 | +11.43 ± 0.15 | +6.23 ± 0.15 | +34.16 ± 0.24 | +45.15 ± 0.23 |
| 10 | 1 | 0.25 | +0.405 | +0.54 ± 0.05 | +1.82 ± 0.06 | +12.82 ± 0.13 | +8.02 ± 0.13 | +37.22 ± 0.21 | +47.18 ± 0.20 |
| 10 | 3 | 3 | +7.953 | +0.59 ± 0.00 | +0.96 ± 0.00 | +5.45 ± 0.00 | +4.49 ± 0.00 | +15.37 ± 0.00 | +16.96 ± 0.00 |
| 10 | 10 | 0.15 | -0.256 | −8.42 ± 0.29 | −4.06 ± 0.29 | +5.01 ± 0.68 | −13.70 ± 0.71 | +35.41 ± 1.18 | +74.93 ± 1.08 |
| 10 | 10 | 0.18 | +0.003 | −3.54 ± 0.21 | +0.46 ± 0.21 | +19.61 ± 0.53 | +3.82 ± 0.55 | +65.71 ± 0.93 | +98.31 ± 0.85 |
| 10 | 10 | 0.21 | +0.239 | −0.73 ± 0.29 | +2.82 ± 0.13 | +27.07 ± 0.40 | +13.48 ± 0.58 | +81.31 ± 0.87 | +108.93 ± 0.66 |
| 10 | 10 | 0.24 | +0.458 | +0.86 ± 0.27 | +4.08 ± 0.03 | +30.91 ± 0.28 | +18.92 ± 0.53 | +89.21 ± 0.78 | +113.22 ± 0.52 |
| 10 | 10 | 1 | +3.560 | +1.93 ± 0.33 | +3.22 ± 0.47 | +20.32 ± 0.42 | +16.61 ± 0.33 | +57.33 ± 0.33 | +63.50 ± 0.41 |
| 20 | 0.1 | 0.17 | -0.236 | −0.07 ± 0.02 | −0.09 ± 0.02 | −0.51 ± 0.05 | −0.55 ± 0.05 | −1.46 ± 0.09 | −1.18 ± 0.09 |
| 20 | 0.1 | 0.19 | -0.091 | −0.01 ± 0.01 | −0.00 ± 0.02 | −0.05 ± 0.04 | −0.13 ± 0.04 | −0.16 ± 0.07 | +0.14 ± 0.07 |
| 20 | 0.1 | 0.205 | +0.013 | +0.02 ± 0.01 | +0.04 ± 0.02 | +0.17 ± 0.04 | +0.07 ± 0.03 | +0.48 ± 0.06 | +0.79 ± 0.06 |
| 20 | 0.1 | 0.22 | +0.113 | +0.02 ± 0.00 | +0.04 ± 0.00 | +0.28 ± 0.00 | +0.16 ± 0.00 | +0.83 ± 0.01 | +1.14 ± 0.01 |
| 20 | 0.1 | 0.25 | +0.304 | +0.04 ± 0.00 | +0.08 ± 0.00 | +0.48 ± 0.00 | +0.35 ± 0.00 | +1.40 ± 0.01 | +1.71 ± 0.01 |

</details>

![Boundary of the stable region](../../../audit/2026-12-31-production/figures/boundary.png)

**Admissible region.**

| Condition | Where it holds | Kind of statement |
|---|---|---|
| rings do not buckle | s above s₀(m₂) = 0.18 to 0.205 for large rings; at m₂ = 0.1 above 0.26 for four turns, 0.27 for six and 0.24 for ten | numerical |
| pair threshold above the cutoff (Theorem 2) | c ≥ 1.03 × 10⁻³. At the largest g allowed (m_V < E_U), s ≥ 0.18 gives c ≥ 0.0063 | proof, with s₀ numerical |
| the photon does not destabilise | tested at x = 0, 1, 3; the self-field stiffens every level (all b_p > 0) | proof for thin rings |
| two- and three-wave levels lie below m and cannot radiate σ | n ≥ 6 at (1, 0.1) and n ≥ 4 at (1.8, 0.9), with the couplings of [section 4.4](04_sensitivity.md). At (1, 0.1) with n = 4 only the two-wave levels do | thin ring |
| σ rate calculable | E_U at least about 4m, see [1.7](01_production.md) | estimate |

**What has actually been counted or evolved:** every sector at (s, m₂) = (1, 0.1), (3, 0.1), (1.8, 0.9), (1, 1), (0.3, 0.1), (1, 10), (3, 3) and (10, 0.1), each for six or ten turns; time evolution at (1, 0.1) only. The rest of the region is inferred from the sign of B. It is not verified point by point.

## 3.4 Time evolution in three dimensions

No symmetry imposed. Hidden gauge field included, photon left out (below 1% of the energy). The lattice action is gauge invariant; energy and Gauss's law are conserved by the equations themselves. Ring with n = 6, time 300, which is about 70 light-crossing times of the radius.

### As frozen (mesh 0.25)

| vibration, 5% of the radius | ω in the evolution | ω of the linear problem, same mesh | ratio | misfit of the sine | verdict (G6a) |
|---|---|---|---|---|---|
| two waves in the plane | 0.0641 | 0.0607 | 1.056 | 4% | pass |
| two waves out of the plane | 0.0820 | 0.0763 | 1.074 | 23% | pass |

| start | added energy | cut open | lattice ring number | mean radius | energy drift | Gauss | verdict |
|---|---|---|---|---|---|---|---|
| kick, 1% of the rest energy | 1.0% | no | −5.60 to −5.49 | 3.44 to 3.82 | 7.5 × 10⁻⁵ | 2.9 × 10⁻⁶ | **fail** (G6b) |
| kick, 3% | 3.0% | no | −5.62 to −5.40 | 3.36 to 4.00 | 4.4 × 10⁻⁴ | 1.6 × 10⁻⁵ | **fail** (G6b) |
| kick, 10% | 10.0% | no | −5.60 to −5.12 | 3.30 to 3.88 | 9.9 × 10⁻⁴ | 3.6 × 10⁻⁵ | recorded, no prediction (G6c) |
| displaced by 30% of the radius | 8.5% | no | −5.67 to −5.40 | 3.26 to 4.11 | 4.2 × 10⁻³ | 4.6 × 10⁻⁵ | recorded, no prediction (G6c) |

**G6b fails and stays failed.** Two reasons, found afterwards ([Amendment 4](PROTOCOL_G_AMENDMENT_4.md)): the "ring number" was a lattice integral that is not an integer and moves with the ring, and the time step was too long for the 3% kick.

### As amended (mesh 0.2, step 0.03 instead of 0.05, integer ring number)

| vibration, 5% of the radius | ω in the evolution | ω of the linear problem, same mesh | ratio | misfit of the sine | verdict (G6a) |
|---|---|---|---|---|---|
| two waves in the plane | 0.0637 | 0.0610 | 1.045 | 3% | pass |
| two waves out of the plane | 0.0807 | 0.0765 | 1.055 | 11% | pass |

| start | added energy | cut open | ring number (integer) | mean radius | energy drift | Gauss | lattice drift, fine/coarse | verdict |
|---|---|---|---|---|---|---|---|---|
| kick, 1% of the rest energy | 1.0% | no | −6 | 3.55 to 3.96 | 8.1 × 10⁻⁵ | 1.5 × 10⁻⁶ | 0.73 (0.64 ± 0.25) | pass |
| kick, 3% | 3.0% | no | −6 | 3.56 to 4.00 | 1.5 × 10⁻⁴ | 2.7 × 10⁻⁶ | 1.05 (0.64 ± 0.25) | **fail** |

**G6b passes for the 1% kick and fails again for the 3% kick.** The ring stays whole in both, with ring number −6 at every sample. What fails after the 3% kick:

- **Energy** drifts by more than the 10⁻⁴ allowed. The excess comes from my energy sum, not from the motion: the sum left out the magnetic energy of the outermost cells, which the waves reach. With it, a repeat of the same run drifts by 6.8 × 10⁻⁵ instead of 1.5 × 10⁻⁴. That was found after the failure and does not change the score.
- **The lattice ring number** did not drift less on the finer mesh. That condition was badly designed: the kick is drawn site by site, so the two meshes show two different motions.

Neither says that the ring breaks. Still, the test is not passed, and there is no third version of it ([Amendment 5](PROTOCOL_G_AMENDMENT_5.md)).

### Box and wall

- **Larger box** (half-width 10.5 instead of 8.5, half-height 6.25 instead of 4.25): the in-plane vibration has ω = 0.0640 against 0.0641, a change of -0.1%. Energy drift 3.7 × 10⁻⁴, ring number −6 throughout.
- **Absorbing wall**, start displaced by 30%: ω = 0.0629 against 0.0638 with a hard wall. The ring radiates and stays whole: ring number −6, not cut open, mean radius 3.24 to 4.17.

## 3.5 Splitting and compact lumps

Both kinds of start relax on the same mesh. The difference is what counts; the energies themselves still move with the mesh.

| n | mesh | ring | compact start | difference | shape of the end state | at rest |
|---|---|---|---|---|---|---|
| 1 | 0.16 | the same state | 112.71 | – | ring-like, flat | yes |
| 1 | 0.2 | the same state | 111.82 | – | ring-like, flat | yes |
| 1 | 0.25 | the same state | 110.48 | – | ring-like, flat | yes |
| 2 | 0.2 | 203.35 | 203.27 | the same state | ring-like, flat | yes |
| 2 | 0.25 | 201.23 | 201.21 | the same state | ring-like, flat | yes |
| 3 | 0.16 | 300.57 | 303.00 | +0.8% | ring-like, flat | yes |
| 3 | 0.2 | 298.75 | 300.95 | +0.7% | ring-like, flat | yes |
| 3 | 0.25 | 295.75 | 297.24 | +0.5% | ring-like, flat | yes |
| 4 | 0.2 | 395.37 | 440.43 | +11.4% | cubic | yes |
| 4 | 0.25 | 391.46 | 434.53 | +11.0% | cubic | yes |
| 5 | 0.2 | 492.49 | 523.67 | +6.3% | elongated | yes |
| 5 | 0.25 | 487.69 | 519.06 | +6.4% | elongated | **no** |
| 5 | 0.25 | 487.69 | 517.58 | +6.1% | elongated | yes |
| 6 | 0.2 | 589.87 | 617.59 | +4.7% | elongated | yes |
| 6 | 0.25 | 584.19 | 612.30 | +4.8% | elongated | **no** |
| 6 | 0.25 | 584.19 | 610.50 | +4.5% | elongated | yes |

Four turns at other couplings: (s, m₂) = (0.3, 0.1) at h = 0.2: ring 241.5, compact 290.8, +20%; (s, m₂) = (1.8, 0.9) at h = 0.25: ring 531.3, compact 608.3, +14%; (s, m₂) = (3, 0.1) at h = 0.25: ring 599.0, compact 673.4, +12%.

**Energy per turn falls with n**, so splitting costs energy: n = 2: 103.1, n = 3: 101.0, n = 4: 100.2, n = 5: 99.7, n = 6: 99.5, n = 8: 99.1, n = 12: 98.6 (axially symmetric solver, s = 1, m₂ = 0.1).

![Energy per turn and kicked rings](../../../audit/2026-12-31-production/figures/stability.png)

## 3.6 Decay channels and lifetimes

| Channel | Status |
|---|---|
| Ring → vacuum | forbidden: ring number |
| Ring → smaller rings | costs energy at every n computed |
| Ring → σ, V quanta | forbidden for the ground state: they carry no ring number |
| Level → σ or V waves | closed in linear order while E < m. **Open for the three-wave levels at n = 4, (s, m₂) = (1, 0.1)**: 678 and 757 GeV against m = 510 GeV. They are resonances, their width is not computed. An earlier version called this closed for all n ≥ 4; that was wrong |
| Level → photon, lepton pair | open; sets the lifetime |

So the ground state has **no decay channel** inside the action. Levels below m live 10⁻²³ to 10⁻¹⁷ s for m = 0.51 TeV and 4 ≤ n ≤ 10 ([table](04_sensitivity.md)). A completion that breaks ring number could make the ground state decay; nothing in this action does.
