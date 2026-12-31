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

**Not every coupling gives a stable ring.** A large ring needs positive bending stiffness B. B changes sign near s = 0.2 ([numbers](../../../audit/2026-12-31-production/theory/stiffness.json), `stiffness.py`):

| s | 0.10 | 0.15 | 0.20 | 0.25 | ≥ 0.3 |
|---|---|---|---|---|---|
| B at m₂ = 0.1 | −0.828 | −0.390 | −0.021 | +0.304 | positive at all nine m₂ |

Below that, large rings buckle: the levels a_p·B/(UR⁴) are negative. The value at s = 0.1 is the same on four meshes. Five of the 71 scanned couplings, all with s = 0.1, lie in this region. The least ratios quoted for the threshold come from s ≥ 0.3, so they do not change. The sector counts and evolutions here are for s = 1, m₂ = 0.1.

## 3.3 Time evolution in three dimensions

No symmetry imposed. Hidden gauge field included, photon left out (below 1% of the energy). The lattice action is gauge invariant; energy and Gauss's law are conserved by the equations themselves. Ring with n = 6, mesh 0.25, time 300, which is about 70 light-crossing times of the radius.

@@G6@@

## 3.4 Splitting and compact lumps

@@G7@@

## 3.5 Decay channels and lifetimes

| Channel | Status |
|---|---|
| Ring → vacuum | forbidden: ring number |
| Ring → smaller rings | costs energy at every n computed |
| Ring → σ, V quanta | forbidden for the ground state: they carry no ring number |
| Level → σ pair or V | closed in linear order while E < m; true for n ≥ 4 at the lightest couplings |
| Level → photon, lepton pair | open; sets the lifetime |

So the ground state has **no decay channel** inside the action. Levels live 10⁻²³ to 10⁻¹⁷ s for m = 0.51 TeV and 4 ≤ n ≤ 10 ([table](04_sensitivity.md)). A completion that breaks ring number could make the ground state decay; nothing in this action does.
