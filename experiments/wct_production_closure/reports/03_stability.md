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

@@G5@@

The only modes at zero are the symmetries: two gauge rotations, shifts and tilts. In sectors 0 and 1 the mesh moves them off zero by 10⁻⁴ or less, so "below −0.002" is counted there.

This is a statement about the mesh. In a finite-dimensional system a strict minimum up to symmetries is orbitally stable (Lagrange and Dirichlet). For the continuum it is strong evidence, not a proof.

### Other couplings

@@FULL@@

At s = 0.3 the rings with six and ten turns have one or two negative directions on coarser meshes and none on the finest. They are stable in the limit of a fine mesh; a coarse mesh softens the oval 2⁺. For ten turns I had predicted none already at h = 0.1. That prediction failed and is recorded in [Amendment 5](PROTOCOL_G_AMENDMENT_5.md). At s = 0.1 the ten-turn ring is unstable, as the negative bending stiffness demands. The count finds negative directions with three to six waves in both planes. **It missed two waves:** on finer meshes they are negative too (section 3.3), and the mesh of 0.125 had hidden them.

So a count on one mesh can err both ways. @@FINE@@

## 3.3 Where rings buckle: the admissible region

A large ring needs positive bending stiffness B. Its levels are a_p·B/(UR⁴). I located B = 0 for all nine m₂ of the scan and checked each root on a finer mesh (it moves by less than 3 × 10⁻⁵ in s; [data](../../../audit/2026-12-31-production/theory/stiffness_boundary.json), `stiffness_boundary.py`):

@@S0@@

Two things follow for B < 0:

- The ring at rest is a saddle.
- Splitting releases energy at large n: Mₙ ≈ nK₀ + πBq₀/n, so with B < 0 smaller rings are lighter per turn.

**Finite rings.** Corrections of order 1/n² shift the boundary. These are the levels of solved rings, extrapolated from three meshes (`boundary_rings.py`):

@@BOUND@@

**Admissible region.**

| Condition | Where it holds | Kind of statement |
|---|---|---|
| rings do not buckle | @@REGION@@ | numerical |
| pair threshold above the cutoff (Theorem 2) | c ≥ 1.03 × 10⁻³. At the largest g allowed (m_V < E_U), s ≥ 0.18 gives c ≥ 0.0063 | proof, with s₀ numerical |
| the photon does not destabilise | tested at x = 0, 1, 3; the self-field stiffens every level (all b_p > 0) | proof for thin rings |
| no level can emit a σ pair or V | n ≥ 4 at the lightest couplings | numerical |
| σ rate calculable | E_U at least about 4m, see [1.7](01_production.md) | estimate |

**What has actually been counted or evolved:** every sector at (s, m₂) = (1, 0.1), (3, 0.1), (1.8, 0.9), (1, 1), (0.3, 0.1), (1, 10), (3, 3) and (10, 0.1), each for six or ten turns; time evolution at (1, 0.1) only. The rest of the region is inferred from the sign of B. It is not verified point by point.

## 3.4 Time evolution in three dimensions

No symmetry imposed. Hidden gauge field included, photon left out (below 1% of the energy). The lattice action is gauge invariant; energy and Gauss's law are conserved by the equations themselves. Ring with n = 6, time 300, which is about 70 light-crossing times of the radius.

### As frozen (mesh 0.25)

@@G6@@

**G6b fails and stays failed.** Two reasons, found afterwards ([Amendment 4](PROTOCOL_G_AMENDMENT_4.md)): the "ring number" was a lattice integral that is not an integer and moves with the ring, and the time step was too long for the 3% kick.

### As amended (mesh 0.2, step 0.03 instead of 0.05, integer ring number)

@@G6R@@

**G6b passes for the 1% kick and fails again for the 3% kick.** The ring stays whole in both, with ring number −6 at every sample. What fails after the 3% kick:

- **Energy** drifts by more than the 10⁻⁴ allowed. @@DIAG@@
- **The lattice ring number** did not drift less on the finer mesh. That condition was badly designed: the kick is drawn site by site, so the two meshes show two different motions.

Neither says that the ring breaks. Still, the test is not passed, and there is no third version of it ([Amendment 5](PROTOCOL_G_AMENDMENT_5.md)).

### Box and wall

@@BOX@@

## 3.5 Splitting and compact lumps

Both kinds of start relax on the same mesh. The difference is what counts; the energies themselves still move with the mesh.

@@G7@@

## 3.6 Decay channels and lifetimes

| Channel | Status |
|---|---|
| Ring → vacuum | forbidden: ring number |
| Ring → smaller rings | costs energy at every n computed |
| Ring → σ, V quanta | forbidden for the ground state: they carry no ring number |
| Level → σ pair or V | closed in linear order while E < m; true for n ≥ 4 at the lightest couplings |
| Level → photon, lepton pair | open; sets the lifetime |

So the ground state has **no decay channel** inside the action. Levels live 10⁻²³ to 10⁻¹⁷ s for m = 0.51 TeV and 4 ≤ n ≤ 10 ([table](04_sensitivity.md)). A completion that breaks ring number could make the ground state decay; nothing in this action does.
