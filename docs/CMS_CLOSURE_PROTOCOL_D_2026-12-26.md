# Protocol D: what the confinement dynamics predicts for CMS, and one independent simulation test

Written on 26 December 2026 before any mass residual of the simulated events was computed. The derivation is in
[CMS_CLOSURE_DERIVATION_2026-12-26.md](CMS_CLOSURE_DERIVATION_2026-12-26.md). Protocols A, B and C and their results are unchanged.

## 1. Governing equations

Static energy, from the existing theory: F = a₄‖Δψ‖² − a₂‖∇ψ‖² + (β/2)‖ψ‖₄⁴ + κᵣ∫|Δψ|²/(|ψ|²+δᵣ²).

Time law, a premise: τψₜₜ − igψₜ = −δF/δψ* − m₀²ψ. This is the general law with constant coefficients, at most two time derivatives, no mixed derivatives and a
conserved phase charge that has F as its static energy. The manuscript's Eq. 11 has the kinetic term with g = 0. The Hamiltonian flow of `wct-pde` is τ = 0.

## 2. Coefficients and their sources

| Quantity | Independent source |
|---|---|
| A = κᵣ/a₄δᵣ², b = 4βδᵣ²a₄/a₂² | none; the theory requires b < 2A/(1+A)² only |
| Length 1/k_s = √(2a₄/a₂) | none |
| Time unit, from τ or g | none |
| Vacuum gap m₀² | none; at least 1/(1+A) for a stable vacuum |
| Size of ħ in units of the field | none |
| Coupling of ψ to quarks and to the electromagnetic current | none; not in the action |

The values used in the calculations (A = 4 and 1, b = 0.1) are examples.

## 3. States and selection rules, fixed by the derivation

1. State: a planar ring with n turns of phase, radius R ≈ nλ₀/2π, torsion zero, stable in the ranges found.
2. Modes: number p along the ring, polarization even (in the plane) or odd (out of the plane) under z → −z.
3. A muon pair from one virtual photon has spin 1. A state with one quantum of mode p has spin at least p. Modes p = 2 and p = 3 are therefore excluded.
4. A muon-pair mass is E₀ + ħω for a direct decay, or lies below ħω for a transition. It is never ħω itself.

## 4. Frozen statement about CMS data

**The theory gives no value for a dimuon frequency, amplitude, phase, width or population weight.** Each needs at least one quantity of section 2 that has no
source. By rule 3 the pair p = 2, 3, whose frequency ratio tends to √6, gives no dimuon structure from single-photon decays.

The unopened files (14 of Run2016H, 15 of Run2016G) therefore **stay unopened**. There is nothing to test in them, and a number chosen now would be a fit.
They are reserved for a prediction with every entry of section 2 fixed in advance.

## 5. Simulation test

**Question.** Protocol C explained the historical residual with a background built from the *measured* momentum and angle spectra. Does the residual also appear in a
simulation that never saw them?

**Simulation.** Official CMS samples for 2016 post-VFP, NanoAODv9: muon-enriched QCD in eight ranges of the hard scale (15 to 470 GeV; records 63164, 63186, 63204,
63222, 63238, 63154, 63174, 63192) with the published cross sections, and Drell–Yan (records 35633, 35671). Same muon selection, same pairs, same 350 bins,
same historical robust fit of degree 7.

**What comes from data.** One prescale factor per trigger, from events with two muons above 33 and 13 GeV, and overall yields. No momentum, angle or
mass spectrum is adjusted. For all opposite-sign pairs two scale factors are used: QCD from the same-sign yield, Drell–Yan from 80 to 100 GeV.

**Channels.** Same-sign pairs; opposite-sign pairs with at least one non-isolated muon; all opposite-sign pairs (the historical selection).

**Reference.** The same fit in the 12 data files of Protocol C, already opened: median of the 12 fitted waves at k = 7.0258.

**Statistic.** The fitted wave (cosine and sine part at k = 7.0258) projected on the direction of the data. 3000 trials per channel without a wave, drawn from the smooth
curve through the simulation, and 3000 with the data shape at the statistics of the simulation.

| Verdict | Rule |
|---|---|
| **The wave appears without measured spectra** | p < 0.01 against no wave, Holm-corrected for three channels |
| **Its size agrees** | two-sided p > 0.05 against the data shape |

Both, one or neither can hold, and each channel is reported. A failure of the first in the same-sign or non-isolated channel would weaken the explanation of Protocol C. A failure of the second means
that the simulation has the effect but not its size. The Υ family, ψ and J/ψ windows are masked as in the historical analysis and are not otherwise simulated.

**Known before the freeze.** Trigger rates, event counts, and the effective number of simulated pairs in a partial sample (about 18,000 to 25,000). No residual, wave or
frequency of the simulated events was computed. The data side was known from Protocol C.

**One evaluation.** `simulated.py evaluate` runs once per channel after this file and the code are committed, on all files of the first six ranges and on those of the two highest ranges that had been
downloaded by then. Cross sections and file counts are in `inputs.json`.
