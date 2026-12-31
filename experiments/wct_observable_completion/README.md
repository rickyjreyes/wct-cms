# WCT collider physics: observable completion

> **Note, later study:** the [production and electromagnetic closure](../wct_production_closure/README.md) withdraws the "Route to 5σ" below. It also shows that the ring-pair rate cannot follow from the action, and proves the in-plane self-field coefficient. The text and verdicts below are kept as written.

Question: does WCT lead to a new collider observable that can be tested in advance?

**Answer.** A chain from a field action to a measurable spectrum exists, but only after replacing WCT's own dynamics by a relativistic theory that keeps the picture of a closed, self-confined phase wave. It predicts where the levels lie and what the spectra look like. It does not predict how often they are produced, and nothing has been observed.

## Verdicts

| Mechanism | Verdict | Why |
|---|---|---|
| Kinetic metric chosen by WCT | UNDERDETERMINED | different metrics are different theories; statics cannot choose |
| Bare rings and balls as particles | OBSTRUCTED | no common speed of light (κ from −0.03 to 0.49) |
| J/ψ, Υ(1S), Z as bare states | FALSIFIED | test F1: κ = 1 to 1e-6, 1e-5, 5e-4 |
| WCT kernel in a relativistic vacuum | OBSTRUCTED | spectral positivity; Lean proof for finite sums |
| WCT kernel as response of a charged medium | MATHEMATICALLY_DERIVED_ONLY | a frame is singled out; no collider map |
| Relativistic neutral ring: level curve in x | CONDITIONALLY_TESTABLE | needs level energies, and masses to fix x |
| Photon and lepton-pair spectra, branching | CONDITIONALLY_TESTABLE | needs an established level |
| Turning ring: even spacing, M² ∝ J | CONDITIONALLY_TESTABLE | weak: any oscillator is evenly spaced |
| Spherical states of WCT | UNDERDETERMINED | every frequency depends on the metric and the size |
| Relativistic droplets, √(30/8) | MATHEMATICALLY_DERIVED_ONLY | generic to drops, no assignment |
| Rest masses in GeV | UNDERDETERMINED | overall scale is free |
| Production rate | UNDERDETERMINED | not derived; suppression expected for few-particle collisions |
| Historical CMS √6 map | FALSIFIED | Protocols C and E; unchanged |

**DERIVED_AND_TESTABLE: none.** The missing pieces are the production rate and an independent choice of the theory.

**Route to 5σ:** existence of a level at the LHC (72 pairs in 450 fb⁻¹), then the ratio test on two rings at a future e⁺e⁻ machine (about 300 photons per level). One ring alone cannot reach 5σ on the ratios with the present theory errors.

## Three corrections made on the way

1. The observed counts of CMS SUS-18-004 were seen before the freeze. That table gives limits only.
2. The errors frozen in Protocol F were too small for rings of 10 to 14 turns: amendment 1.
3. The ring's own magnetic field had been left out and is not small: amendment 2.

## Contents

| Deliverable | File |
|---|---|
| 1 Dynamics and relativity | [reports/01_dynamics.md](reports/01_dynamics.md) |
| 2 Electromagnetic coupling | [reports/02_electromagnetic.md](reports/02_electromagnetic.md) |
| 3 Spherical and other states | [reports/03_states.md](reports/03_states.md) |
| 4 Mass and scales | [reports/04_scales.md](reports/04_scales.md) |
| 5, 6, 8 Observable, experiments, statistics | [reports/05_observable.md](reports/05_observable.md) |
| 7 Predictions and protocol | [registry](../../audit/2026-12-31-observable/registry.json), [Protocol F](reports/PROTOCOL_F.md), amendments [1](reports/PROTOCOL_F_AMENDMENT_1.md) and [2](reports/PROTOCOL_F_AMENDMENT_2.md) |
| 9 Code and tests | this folder, `tests/test_wct_observable.py`, commands in [run_theory.txt](run_theory.txt) |
| 10 Lean | [formal/ObservableCompletion.lean](formal/ObservableCompletion.lean), output in `audit/2026-12-31-observable/lean_check.txt` |
| 11 Manuscript | [manuscript/](manuscript/) |
| 12 Figures | `audit/2026-12-31-observable/figures/` |

Receipts: `audit/2026-12-31-observable/receipts.json`, separate for mathematical, numerical and empirical results.

## Not done

- Production rate of a ring in any collision.
- Evolution of the healthy ring in time (its second variation is positive in every sector examined).
- The electric field's share of the ring's inertia, and two-photon decays.
- Rings with twist.
