# Collider production and electromagnetic closure

Question: does the relativistic confined-ring model give a collider prediction that can be proved wrong, from its own action and without fitted couplings?

**Answer.** Yes for the wave's own charged quantum, if the wave carries integer electric charge and the action is still valid at the pair threshold. No for the rings themselves: their pair rate cannot follow from the action, and this is proved. What can be said about rings is where they start.

This is **not** physical closure. The charge, the mass scale and the ring-pair rate all have to come from outside the action.

## Results

| Question | Result | Status |
|---|---|---|
| Production of the charged quantum σ^± | πα²q²Q²β³/(3s) at leading order; below about 0.5 TeV excluded by published limits | conditional: charge 1, and cutoff E_U at least about 4m |
| Least energy for a ring pair | proved without the photon (it lowers solved rings by less than 1%): n × E_U. With E_U ≥ 4m and the limit: above 2.0 n TeV. In the sampled couplings: above 6.6 n TeV | proof; the larger number is a sample, not a bound |
| Rate of ring pairs | cannot follow from the action | obstruction, proved |
| Field coefficients F_p, G_p, k_p | closed forms for every number of waves | proved, and checked by two other methods |
| Relations between levels without a coupling | 5E²(3⁺) = 66E²(2⁻) − 60E²(2⁺), 5E²(3⁻) = 48E²(2⁻) − 40E²(2⁺) and four more | proved to leading order; solved rings agree (scores in [report 6](reports/06_scorecard.md)) |
| Do they single out this model? | no: every thin current ring without tension obeys them | proved |
| Stability | at rest a strict energy minimum on the mesh for every angular sector counted. Large rings need s above 0.18 to 0.205; at m₂ = 0.1, rings with four to ten turns need 0.24 to 0.27 ([report 3](reports/03_stability.md)) | numerical |
| Earlier 5σ projections | withdrawn | |

**Acceptance criteria of the task**

| | Criterion | Met? |
|---|---|---|
| 1 | falsifiable production and decay from the action | only for the charged quantum, and only for E_U ≳ 4m. It has no decay |
| 2 | rigorous bound that allows an exclusion | the bound on the threshold is rigorous; turning it into TeV needs the charge assumption and the published limit |
| 3 | distinctive observable without a coupling | in form only: it separates rings from other bound systems, not this model from other rings |
| 4 | rigorous obstruction | **yes**: Theorem 3 |

## Read this first

- **Integer charge is an assumption.** The action has a phase symmetry; it does not say that this is electromagnetism. Without it, nothing here couples to light.
- **Finding σ would not identify the model.** Any stable charged singlet scalar looks the same.
- **Frozen tests failed.** G1, G2 and G6b failed as frozen. G1 failed again under the first amendments, and so did G6b for the 3% kick on the finer mesh. The passing scores of G1 and G2 come from repairs chosen after seeing runs. All versions are in [report 6](reports/06_scorecard.md).
- **3.55 n m is the least of a sample**, not a universal bound.
- **Two rings do not give 5σ.** An earlier version multiplied p-values. Withdrawn in [Amendment 5](reports/PROTOCOL_G_AMENDMENT_5.md).
- The energy floor (Theorems 1 and 2) was found after the freeze.

## Contents

| Deliverable | File |
|---|---|
| Frozen protocol, amendments | [PROTOCOL_G](reports/PROTOCOL_G.md), [1](reports/PROTOCOL_G_AMENDMENT_1.md), [2](reports/PROTOCOL_G_AMENDMENT_2.md), [3](reports/PROTOCOL_G_AMENDMENT_3.md), [4](reports/PROTOCOL_G_AMENDMENT_4.md), [5](reports/PROTOCOL_G_AMENDMENT_5.md) |
| Production: derivation, obstruction, ledger | [reports/01_production.md](reports/01_production.md) |
| Electromagnetic coefficients: derivation, ledger, solver | [reports/02_electromagnetic.md](reports/02_electromagnetic.md) |
| Stability and lifetimes | [reports/03_stability.md](reports/03_stability.md) |
| Sensitivity, old projections, uniqueness | [reports/04_sensitivity.md](reports/04_sensitivity.md) |
| Inventory of claims and assumptions | [reports/05_claims.md](reports/05_claims.md) |
| Scorecard: frozen, amended, refined, holdout | [reports/06_scorecard.md](reports/06_scorecard.md) |
| Handoffs to other repositories | [reports/07_handoffs.md](reports/07_handoffs.md) |
| Manuscript | [manuscript/production_closure.pdf](manuscript/production_closure.pdf) |
| Lean | [formal/ProductionClosure.lean](formal/ProductionClosure.lean), [output](../../audit/2026-12-31-production/lean_check.txt) |
| Receipts | [receipts.json](../../audit/2026-12-31-production/receipts.json) |
| Tests | `tests/test_wct_production.py` |

## Reproduce

```
python loop_field.py out.json                                  # closed forms, brute-force check
python vertices.py out.json                                    # vertices, unitarity limits
python coupling_region.py out.json 1.0                         # one line of the scan
python energy_bound.py out.json region_*.json                  # floor and threshold
python rates.py out.json CT18LO_0000.dat CT14lo_0000.dat       # needs the LHAPDF grid files
python sensitivity.py out.json CT18LO_0000.dat CT14lo_0000.dat
python charged_scan.py out.json 10 0.16 1                      # one charged ring: turns, mesh, x
python closure_scan.py charged_scan registry_g.json out.json   # score of G1 to G4
python sectors.py out.json count 6 0 0.25 1 0 48 1             # negative directions, sectors 0 to 48
python stability.py out.json kick n=6 share=0.03               # three-dimensional evolution (needs gcc)
python refined.py score out.json                               # refined rule and the 17-turn holdout
python loop_modes.py out.json 10                               # field coefficients, third derivation
python production_checks.py out.json CT18LO_0000.dat CT14lo_0000.dat   # cross-sections, gauge invariance, cutoff, second derivation
python cutoff_window.py out.json                               # what is calculable below the cutoff
python identification.py out.json                              # chance that unrelated lines imitate a ring
python stiffness_boundary.py out.json                          # zero of the bending stiffness
python boundary_rings.py out.json 6 0.1 0.3,0.25               # softest levels of solved rings: turns, m2, s
python stability_verdicts.py stability_folder charged_scan/s1_m.1_n6_x0_h.25_far6.json out.json   # score of G5 to G7
python scorecard.py out.md                                     # all scores side by side
```

Parton densities are not stored here; their hashes are in the outputs.
