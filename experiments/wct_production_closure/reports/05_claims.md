# 5. Inventory of claims

**Resolved** = proved or derived from the action. **Conditional** = needs an assumption the action does not contain, or rests on numbers without a proof. **Obstructed** = shown not to follow. **Falsified** = tested and wrong, or excluded by published data.

## Resolved

| Claim | How | Where |
|---|---|---|
| Vertices, particles, selection rules of the action | expansion to fourth order, gauge check | [1](01_production.md) |
| Every state of ring number n has E ≥ 12π²√(2s/(9s+2)) n F/g (photon off) | proof; form identity symbolic, inequalities in Lean | [1.4](01_production.md) |
| Pairs of ring number ±n start above n E_U for c ≥ 1.03 × 10⁻³ | proof in closed form | [1.4](01_production.md) |
| F_p, G_p, k_p for every p | proof; brute-force double sums for p ≤ 5 | [2](02_electromagnetic.md) |
| Relations between levels without a coupling (leading order in 1/n²) | algebra in Lean; solved rings | [2](02_electromagnetic.md) |
| Ring number is exactly conserved, rings only as n with −n | degree of the map; abelian vacuum has degree 0 | [1.2](01_production.md) |
| One-photon or Z production of all ring pairs ≤ 6π/s (leptons), 2π/3s (quarks) | unitarity, J = 1 | [1.5](01_production.md) |

## Conditional

| Claim | Condition |
|---|---|
| σ^± pairs at πα²q²Q²β³/(3s): absolute rate | the phase of σ is electromagnetic, integer charge |
| Ring pairs start above 3.6 n TeV | the same, plus the published 0.51 TeV limit, plus Mₙ ≥ 3.5 n m from a scan of 71 couplings |
| No ring pattern at the LHC or at e⁺e⁻ machines up to 3 TeV | the same |
| The ring is a strict energy minimum in all angular sectors | on the lattice, at the couplings and windings computed; the continuum limit is by convergence, not proof |
| Large rings have positive bending stiffness only for s above about 0.2 | string solver, four meshes at s = 0.1 |
| Rings do not split | energies of rings with 2 to 12 turns at s = 1, m₂ = 0.1 |
| No compact lump lies below the ring | only the starts tried; not a proof of the global minimum |
| Lifetimes of the levels | thin ring, lowest multipole; tens of percent at n = 4 |
| Reach of colliders | acceptance 0.15 to 0.6 |

## Obstructed

| Claim | Why |
|---|---|
| Rate of ring pairs from the action | an allowed and necessary counterterm moves it by any factor and leaves the ring alone; the threshold lies above the action's validity (Theorems 2 and 3) |
| Mass scale in GeV | F is free |
| Charge of the wave | not in the action |
| WCT functional as the source of this action | the previous study: no common speed of light, no admissible vacuum kernel |
| Production by one photon of two ground-state rings | charge conjugation |

## Falsified or withdrawn

| Claim | Why |
|---|---|
| Charged quantum below 0.51 TeV, integer charge | published CMS and OPAL limits |
| 5σ from 300 photons per level at 365 GeV | no admissible ring is light enough |
| 5σ from 72 soft pairs at the LHC with rings of 4 or more turns | the same |
| Level energies of a few GeV | the same |
| G1 and G2 at the frozen mesh h = 0.2 | failed; mesh too coarse and modes mislabelled (Amendment 2) |
| Frozen solver with charge | wrong: missing face on the axis (Amendment 1) |
| Historical √6 map to the CMS residual | unchanged: failed in Protocols C and E |

## Assumptions made in this study

1. Integer charge of σ, singlet hypercharge.
2. Validity limit = tree partial wave of 1/2.
3. The hidden vector must lie below that limit; otherwise the action has no right to contain it.
4. K = 1.2 ± 15% for proton collisions; leading-order parton densities (CT18LO, cross-checked with CT14lo).
5. Acceptance for stable charged particles as inferred from the published limit.
6. Photon left out of the 3D evolution (its share of the energy is below 1%).
