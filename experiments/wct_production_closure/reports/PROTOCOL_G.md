# Protocol G: production and electromagnetic closure

Frozen on 2026-12-31, before the charge was switched on in the coupled solver, before any stability run and before any sensitivity number. All numbers are in [registry_g.json](../../../audit/2026-12-31-production/registry_g.json).

## Known before the freeze

- The proofs and closed forms in `loop_field.py`, the vertices and unitarity limits in `vertices.py`, the coupling scan (71 points), the pair rates.
- The coupled solver had run once, **without charge** (n = 6), and agreed with the earlier code. The evolution code had run 4 time units on a coarse n = 4 ring to test conservation laws.
- Published lower limits on stable charged scalars, read from papers: 98 GeV ([OPAL](https://arxiv.org/abs/hep-ex/0305031)), 0.51 to 0.52 TeV ([CMS](https://arxiv.org/abs/2410.09164), singlet). In the CMS paper I also saw the efficiency table and the mass-limit table. No event counts or spectra were used. P1 is therefore **not blind** below 0.52 TeV; its prospective part is above.

## Assumptions, all of them

1. The relativistic ring action of the previous study, unchanged. It replaces the WCT functional; it does not follow from it.
2. The exact phase symmetry of the wave σ is electromagnetic, with integer charge. The action does not say so. Without it nothing here couples to light.
3. Above the Z mass, σ is a singlet with hypercharge equal to its charge. This adds no parameter.
4. The action is trusted only below the energy where its tree amplitudes reach the unitarity limit (partial wave 1/2).

## Tests of my own formulas (G1 to G7)

They can show that a formula is wrong. They are not evidence for a particle. Failures stay in the record. If a test cannot run at the frozen settings, that counts as not passed and any rerun is labelled as such.

## Statements for experiments (P1 to P4)

P1 fixes absolute rates. P2 to P4 need a ring to be seen. The statistical rules are in the registry.

**What would count as closure:** a rate for ring pairs that follows from the action, or a proof that it cannot. Agreement of G1 to G7 alone is not closure.
