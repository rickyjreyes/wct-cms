# 5. Inventory of claims

**Resolved** = proved or derived from the action. **Conditional** = needs an assumption the action does not contain, or rests on numbers without a proof. **Obstructed** = shown not to follow. **Falsified** = tested and wrong, or excluded by published data.

## Resolved

| Claim | How | Where |
|---|---|---|
| Vertices, particles, selection rules of the action | expansion to fourth order, gauge check | [1](01_production.md) |
| Every state of ring number n has E ≥ 12π²√(2s/(9s+2)) n F/g (photon off) | proof; form identity symbolic, inequalities in Lean | [1.4](01_production.md) |
| Pairs of ring number ±n start above n E_U for c ≥ 1.03 × 10⁻³, which holds wherever large rings are stable (s ≥ 0.18) | proof in closed form; the value 0.18 is numerical | [1.4](01_production.md) |
| Mₙ > n m/2 | same proof with m < E_U | [1.4](01_production.md) |
| Tree cross-sections of σ, Compton gauge invariance, cutoff E_U | derived twice, no shared formula | [1.6](01_production.md) |
| F_p, G_p, k_p for every p | proof with p symbolic; brute-force double sums for p ≤ 5; a separate mode sum for p ≤ 10, equal to 10⁻¹³ | [2](02_electromagnetic.md) |
| Moving a ring rigidly costs nothing and carries exactly its rest mass, field included | same three ways | [2](02_electromagnetic.md) |
| Relations between levels without a coupling (leading order in 1/n²) | algebra in Lean; solved rings | [2](02_electromagnetic.md) |
| Ring number is exactly conserved, rings only as n with −n | degree of the map; abelian vacuum has degree 0 | [1.2](01_production.md) |
| One-photon or Z production of all ring pairs ≤ 6π/s (leptons), 2π/3s (quarks) | unitarity, J = 1 | [1.5](01_production.md) |

## Conditional

| Claim | Condition |
|---|---|
| σ^± pairs at πα²q²Q²β³/(3s): absolute rate | the phase of σ is electromagnetic, integer charge; leading order, E_U at least about 4m |
| m above 0.50 TeV | the same, singlet, stable; published CMS and OPAL limits. No limit follows if E_U < 2m |
| Ring pairs start above 2.0 n TeV | the line above and Theorem 2; no scan needed |
| Ring pairs start above 6.6 n TeV (E_U ≥ 4m) or 3.6 n TeV (no demand on E_U) | the same, with a **sampled** least ratio from 66 couplings instead of a proof |
| No ring pattern at the LHC or at e⁺e⁻ machines up to 3 TeV | sampled ratio; by proof alone n = 3 to 6 stays open at the LHC |
| The ring is a strict energy minimum in all angular sectors | on the lattice, at the couplings and windings computed; the continuum limit is by convergence, not proof |
| Large rings have positive bending stiffness only for s above 0.18 to 0.205, depending on m₂ | string solver, root found for nine m₂ and checked on a finer mesh |
| At m₂ = 0.1, rings are stable for s above 0.26 (4 turns), 0.27 (6), 0.24 (10) and 0.20 (20) | levels with two to four waves of solved rings, extrapolated from three meshes; errors 0.003 to 0.006 |
| Rings do not split | energies of rings with 2 to 12 turns at s = 1, m₂ = 0.1 |
| No compact lump lies below the ring | only the starts tried; not a proof of the global minimum |
| Lifetimes of the levels | thin ring, lowest multipole; tens of percent at n = 4 |
| Reach of colliders | acceptance 0.15 to 0.6; E_U at least about four times the mass reached |
| Chance that a non-ring imitates a ring: a few times 10⁻³ per ring at 1% resolution | statistical model of Amendment 5; depends on the prior by a factor of 2 to 6 |

## Obstructed

| Claim | Why |
|---|---|
| Rate of ring pairs from the action | an allowed and necessary counterterm moves it by any factor and leaves the ring alone; the threshold lies above the action's validity (Theorems 2 and 3) |
| Mass scale in GeV | F is free |
| Charge of the wave | not in the action |
| WCT functional as the source of this action | the previous study: no common speed of light, no admissible vacuum kernel |
| Production by one photon of two ground-state rings | charge conjugation |
| Telling this model from other tension-free current rings by the level relations | they are exactly degenerate; only 1/n² terms and the link to m differ |

## Falsified or withdrawn

| Claim | Why |
|---|---|
| Charged quantum of charge 1 below about 0.5 TeV, if its rate is calculable | published CMS and OPAL limits |
| 5σ from 300 photons per level at 365 GeV | no admissible ring is light enough |
| 5σ from 72 soft pairs at the LHC with rings of 4 or more turns | sampled ratio and CMS limit; the rate does not follow in any case |
| 4.8σ and 5.3σ from two rings | product of p-values, no look-elsewhere (Amendment 5) |
| K = 1.2 for the charged quantum | official cross-sections give 1.02 with these densities |
| "3.55 n m" as a lower bound | only the least of a sample |
| Level energies of a few GeV | the same |
| No level of a ring with n ≥ 4 can radiate σ | wrong at n = 4, (s, m₂) = (1, 0.1): the three-wave levels lie above m |
| G1 and G2 at the frozen mesh h = 0.2 | failed; mesh too coarse and modes mislabelled (Amendment 2) |
| G1 on the amended meshes, 4 of 6 ratios | failed; passes only with a rule chosen afterwards (Amendment 4) |
| G2 without charge under Amendment 2 | failed; passes with one finer mesh (Amendment 3) |
| G6b at h = 0.25 | failed: the lattice ring number and, for the 3% kick, the energy drift beyond the limits |
| G6b at h = 0.2, 3% kick | failed again: energy drift 1.5 × 10⁻⁴ against 10⁻⁴, and the lattice ring number drifts no less. The 1% kick passes |
| Sector count on one mesh is safe | wrong: at s = 0.1 the mesh 0.125 hid two negative directions |
| No negative direction for ten turns at s = 0.3 on mesh 0.1 | predicted, failed; none on mesh 0.075 |
| Frozen solver with charge | wrong: missing face on the axis (Amendment 1) |
| Historical √6 map to the CMS residual | unchanged: failed in Protocols C and E |

## Assumptions made in this study

1. Integer charge of σ, singlet hypercharge.
2. Validity limit = tree partial wave of 1/2.
3. The hidden vector must lie below that limit; otherwise the action has no right to contain it.
4. K = 1.2 ± 15% for proton collisions as frozen, 1.02 ± 10% as corrected; leading-order parton densities (CT18LO, cross-checked with CT14lo).
5. Acceptance for stable charged particles as inferred from the published limit.
6. Photon left out of the 3D evolution (its share of the energy is below 1%).
