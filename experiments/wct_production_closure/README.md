# Collider production and electromagnetic closure

Question: does the relativistic confined-ring model give a collider prediction that can be proved wrong, from its own action and without fitted couplings?

**Answer.** Yes for the wave's own charged quantum, if the wave carries integer electric charge. No for the rings themselves: their pair rate cannot follow from the action, and this is proved. What can be said about rings is where they start, and that is out of reach of the LHC and of e⁺e⁻ machines up to 3 TeV.

This is **not** physical closure. The charge, the mass scale and the ring-pair rate all have to come from outside the action.

## Results

| Question | Result | Status |
|---|---|---|
| Production of the charged quantum σ^± | πα²q²Q²β³/(3s), no free coupling; excluded below 0.51 TeV by published limits | conditional on integer charge |
| Least energy for a ring pair | proved: above n × the energy where the action stops being valid. With the published limit: above 3.6 n TeV | proof, and a numerical scan |
| Rate of ring pairs | cannot follow from the action | obstruction, proved |
| Field coefficients F_p, G_p, k_p | closed forms for every number of waves | proved |
| Relations between levels without a coupling | 5E²(3⁺) = 66E²(2⁻) − 60E²(2⁺), 5E²(3⁻) = 48E²(2⁻) − 40E²(2⁺) and four more | proved to leading order, confirmed by the coupled equations |
| Stability | strict energy minimum in every angular sector on the mesh; survives finite kicks | numerical |
| Earlier 5σ projections | withdrawn: rings light enough are excluded | |

**Acceptance criteria of the task:** (1) met for the charged quantum only; (2) met by the threshold bound; (3) met in form, but the relations hold for any thin current ring without tension, not only for this model; (4) met.

## Read this first

- **Integer charge is an assumption.** The action has a phase symmetry; it does not say that this is electromagnetism. Without it, nothing here couples to light.
- **Finding σ would not identify the model.** Any stable charged singlet scalar looks the same.
- **The frozen tests G1 and G2 failed at the frozen mesh**, and the frozen solver had a fault. Both are kept, with two amendments. See [report 2](reports/02_electromagnetic.md).
- The energy floor (Theorems 1 and 2) was found after the freeze.

## Contents

| Deliverable | File |
|---|---|
| Frozen protocol, amendments | [PROTOCOL_G](reports/PROTOCOL_G.md), [1](reports/PROTOCOL_G_AMENDMENT_1.md), [2](reports/PROTOCOL_G_AMENDMENT_2.md) |
| Production: derivation, obstruction, ledger | [reports/01_production.md](reports/01_production.md) |
| Electromagnetic coefficients: derivation, ledger, solver | [reports/02_electromagnetic.md](reports/02_electromagnetic.md) |
| Stability and lifetimes | [reports/03_stability.md](reports/03_stability.md) |
| Sensitivity, old projections, uniqueness | [reports/04_sensitivity.md](reports/04_sensitivity.md) |
| Inventory of claims and assumptions | [reports/05_claims.md](reports/05_claims.md) |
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
```

Parton densities are not stored here; their hashes are in the outputs.
