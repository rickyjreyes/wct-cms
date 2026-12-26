# Does the confinement dynamics predict the CMS spectrum?

26 December 2026. [Derivation](CMS_CLOSURE_DERIVATION_2026-12-26.md), [Protocol D](CMS_CLOSURE_PROTOCOL_D_2026-12-26.md) (frozen in commit `c5a636a`), [LaTeX section](CMS_CLOSURE_SECTION_2026-12-26.tex).
All earlier verdicts stand.

## Answer

**No. The theory now gives a real vibration spectrum, but not a CMS prediction, and the missing pieces can be named.**

- **√6 does come out of the field dynamics.** A large wound ring without net current bends out of its plane with ωₚ ∝ p√(p²−1), so ω₃/ω₂ → √6. This was derived, not put in. It needs one premise the theory does not contain: a wave-type law for time.
- **Those modes cannot make the CMS pattern.** Modes p = 2 and p = 3 have spin of at least 2 and 3. A muon pair from one photon has spin 1. Their energies are also not masses.
- **No frequency, size, width or energy in GeV follows.** The time law, the constants and the coupling to quarks and light have no independent source. No reserved CMS file was opened, because there is nothing to test in it.
- **Conventional physics is confirmed independently.** Official CMS simulation, with no measured spectrum put in, shows the historical wave: 10.8% against 11.4% in the data.

## 1. The chain, link by link

| Link | Status |
|---|---|
| F[ψ] → ring | **Closed**, from LHC PR 14; recomputed here with a separate code |
| Ring → operator | **Closed for thin rings.** The operator is not H_γ (section 2) |
| Operator → frequencies | **Closed if a time law is assumed.** One number of that law, G²/τ, decides the ratios |
| Frequencies → masses | **Open.** Mass is E₀ + ħω, and the ring's inertia depends on direction |
| Masses → muon pairs | **Blocked** for p = 2 and 3 by spin; coupling missing for all |
| Muon pairs → k | **Not reached** |

## 2. What was derived

**The manuscript's operator is not what the functional gives.** H_γ is strictly positive. The true operator must vanish for shifts, tilts and phase changes. Out of the plane it is (B/2S)(∂ₛ⁴ + κ²∂ₛ²): curvature multiplies a derivative and is not a
potential. Even for the manuscript's own frame-locked field, F gives H_γ with a negative sign plus a new fourth-order operator K_γ. Its scaling law therefore does not carry over, because the full theory has a length.

**√6, computed from the full second variation with no adjusted number:**

| Turns | 14 | 20 | 28 | 40 | extrapolated | √6 |
|---|---|---|---|---|---|---|
| ω₃/ω₂ | 2.188 | 2.292 | 2.360 | 2.404 | 2.447 | 2.449 |

![Modes](../audit/2026-12-26-closure/figures/fig1_modes.png)

**With a net current the ratio is not √6.** Each mode splits in two, with ratios between 1.5 and 4. Only their geometric mean keeps √6. Translated to k, that is any value from 4.5 to 15.5. The historical 7.026 lies inside, which is no evidence.

![Time law](../audit/2026-12-26-closure/figures/fig2_time_law.png)

**The factor n is resolved.** Locking the phase to curvature with winding n requires a total curvature of 2πn. A circle has 2π. So both mass rules agree only for n = 1, and ⟨∂ₛφ⟩ = n⟨√(κ²+τ²)⟩ otherwise. The functional fixes the phase rate; the
curvature follows. Neither equals the energy, which grows with n.

**Rest energy is not established.** The ring is 2.6 to 4.2 times harder to push sideways than along its axis. A relativistic particle has one inertia, E₀/c².

**Neutral rings select their own norm.** For zero charge the vacuum gap m₀² fixes the norm, and 20-turn rings were stable at all four gaps tried between 0.357 and 0.371.

## 3. What is missing

1. A relativistic theory of the medium whose static energy is F. It must supply the time law and a preferred time direction.
2. Independent values of A, b, k_s, the time unit, m₀² and ħ in units of the field.
3. A term that couples ψ to quarks and to the electromagnetic current.
4. A state with spin 1 whose excitations have the ratio in question. The rings computed here have only one single-mode candidate well below the escape threshold, stretching with p = 1, and one mode is not a ladder.

With 1 to 3 supplied, the modes p = 2 and 3 of the ring would still not explain a dimuon recurrence. This does not refute the general framework. It rules out this route through it.

## 4. The simulation test

Protocol C used the measured momentum and angle spectra to explain the residual. That shows the data can be described without a wave in mass, but not that known physics predicts it. Here the input is official CMS simulation: 198 million muon-enriched QCD events and 1 million Drell–Yan events. From data come only
one prescale per trigger and overall yields.

| Channel | Wave in data | Wave in simulation | No wave, corrected p | Appears | Same size, p | Size agrees |
|---|---|---|---|---|---|---|
| Same sign | 9.9% | 8.5 ± 0.7% | 0.001 | **yes** | 0.18 | **yes** |
| Opposite sign, not isolated | 7.2% | 6.5 ± 0.6% | 0.001 | **yes** | 0.021 | **no** |
| All opposite sign (historical) | 11.4% | 10.8 ± 0.5% | 0.001 | **yes** | 0.22 | **yes** |

The value 0.001 is the smallest possible with 3000 trials. The waves are 10 to 20 standard deviations from zero.

![Simulation](../audit/2026-12-26-closure/figures/fig3_simulation.png)

**Limits, found after the evaluation.**

- **Below 9 GeV the simulation is poor.** Its residual there is about twice that of the data, and much more in same-sign pairs. The overall agreement in size is therefore partly fortunate.
- Between 12 and 75 GeV the sizes are 9.5, 9.6 and 12.0% against 10.9, 8.2 and 10.5% in data, with a shifted phase. The simulation has the effect at the right size, not an exact copy.
- With the frequency left free, the simulation prefers k = 7.7, 7.9 and 5.5; the data at equal statistics give 6.6, 7.4 and 7.3. The frequency is not a stable property of either.
- The Υ and ψ families are masked, not simulated.

## 5. Inventory of failures and open results

| Item | Status |
|---|---|
| H_γ as the effective operator of the closure functional | **fails**, proved |
| Dilation theorem for the full theory | **does not apply**; the theory has a length |
| √6 for finite rings, or with a net current | **not exact**; a limit only |
| √6 modes as source of dimuon structure | **excluded** by spin for single-photon decay |
| Mode energy as particle mass | **fails**; the ratio of masses is below that of frequencies |
| Ring energy as relativistic rest mass | **fails** in the simplest time law |
| Curvature mass rule for n > 1 | **fails** by the factor n |
| Simulation: size in non-isolated opposite-sign pairs | **misses** the frozen rule, p = 0.021 |
| Simulation below 9 GeV | **poor** |
| Prescribed quarkonium circles, 16 frequencies, 12 sequences (Protocols A to C) | failures stand |
| Historical 12.3% wave in mass (Protocol C) | exclusion stands; weaker waves, up to about 5.5%, remain possible |
| Dielectron validation (Protocol C) | stays inconclusive |
| Time law, constants, coupling | **open**; not derivable from F |

## 6. Limits of the derivation

- Ring results are numerical for two values of A and one of b. The reduced theory is a thin-ring expansion without error bounds.
- The time law is general only within its stated class: constant coefficients, two time derivatives, no mixed derivatives.
- The spin rule uses semiclassical quantization of a symmetric rotor and assumes the axisymmetric ring.
- The existence proof taken from LHC PR 14 has not been reviewed by others.
- Eight simulated ranges start at a hard scale of 15 GeV. Softer events are not included.

## 7. Reproduce

```bash
pip install -e .[dev]
```

```bash
cd experiments/wct_closure && python ring_study.py list
```

| Command | Time |
|---|---|
| `python ring_study.py JOB` | 30 s to 2.5 min per job |
| `python symbolic.py` | 30 s |
| `python observable.py` and `python figures.py` | seconds |
| `python simulated.py evaluate CHANNEL`, then `combine` | 1 to 2 min per channel, from the stored histograms |
| `python download.py FOLDER`, then `simulated.py reduce` | about 20 min, network needed |
| `pytest -q tests/test_wct_closure.py` | 30 s |
