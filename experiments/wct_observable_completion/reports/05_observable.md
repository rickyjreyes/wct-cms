# 5. Observable, statistics and experiments

Code: `pair_endpoints.py`, `ring_statistics.py`, `photon_boxes.py`, `finite_size.py`, `self_field.py`, `summary.py`, `experiments.py`. Protocol: [F](PROTOCOL_F.md), [amendment 1](PROTOCOL_F_AMENDMENT_1.md), [amendment 2](PROTOCOL_F_AMENDMENT_2.md).

## 5.1 The chain

| Step | Status |
|---|---|
| Field action | healthy relativistic theory, chosen to exist, not derived from WCT |
| Stable confined state | neutral ring, winding conserved: stable, leaves the detector unseen |
| Quantised excitation | levels 2^±, 3^± with K = ±p |
| Permitted interaction | current of the wave, assumed electromagnetic |
| **Production amplitude** | **not derived.** A ring holds 20 or more quanta; collisions of few particles make such objects with a rate that is [exponentially small](https://arxiv.org/abs/1103.0013). In heavy-ion collisions that need [not hold](https://arxiv.org/abs/1705.07052). |
| Detector-level observable | shapes and positions derived; yields free |

The missing step decides the character of the test: a pattern can be found, its absence proves nothing.

## 5.2 Observable A: soft lepton pairs with missing momentum

dN/d ln m = Σ_j Y_j S_j(m/E_j) + background. Shapes S_j from report 2; free: the lowest energy, x, four yields.
Background and errors: CMS prediction for 137 fb⁻¹ ([SUS-18-004](https://arxiv.org/abs/2111.06296), Table 4, missing momentum above 200 GeV): 270 events. Smooth in ln m, three 10% nuisance terms, 1% mass resolution, 5% bins.

| | 137 fb⁻¹ | 450 fb⁻¹ | 3000 fb⁻¹ |
|---|---|---|---|
| Pairs for 3 / 5 / 6σ local, one level at 5 GeV | 20 / 39 / 49 | 34 / 64 / 81 | 87 / 161 / 201 |

- **Null distribution** by weighted toys with varying background: q ≥ 9, 16, 25, 36 has global p = 3.1e-3, 5.4e-5, 6.1e-7, 2.8e-9, that is 2.7, 3.9, 4.85, 5.8σ. Two proposal distributions agree from q = 16 up; 1000 direct toys give 36 above q = 4 (weighted: 29) and 2 above q = 9 (weighted: 3.1).
- **Coverage** (240 toys each): 68% intervals cover 70, 73, 89%; 95% intervals 99%. They are conservative where yields sit at zero.
- **The pattern is not identifiable here.** A second level at 10⁴ pairs gives only 2ΔlnL = 7.3, and wrong ratios are rejected by 2.6 to 7.0. Observable A can show that something exists, not that it is a ring.

## 5.3 Observable B: photon boxes at fixed beam energy

In e⁺e⁻ → X*X̄ at fixed energy every level gives a flat box in photon energy between E_j e^{−η} and E_j e^{+η}. The geometric mean of the edges is the level energy for any speed, and **all boxes have the same logarithmic width**, a check no unrelated lines would pass by accident.

| Reference: 2% resolution, background 100 per unit ln E, η = 0.3 | |
|---|---|
| Photons for 5σ existence | 48 |
| Photons per level for a 5σ second level | 60 |
| 100 photons per level against wrong ratios 1.5, 1.66, 1.94, 2.0 | 2ΔlnL = 15, 21, 21, 21 |
| Injection and recovery, 100 and 300 photons (60 toys each) | bias below 0.2%; 38 and 38 in 68%, 56 and 55 in 95% |

**The ratio test**, the only one that identifies the ring. Null: three unrelated levels, uniform in ln E over a factor ten.

| Assumption | Best significance for one ring |
|---|---|
| Protocol F as frozen | 4.3σ |
| Amendment 1, no electric self-field | 4.9σ |
| Amendment 2, x known to 5% from masses | 4.7σ |
| Amendment 2, x free | 3.2σ |

**So 5σ for the theory needs two rings of different winding**, about 300 photons per level each. Better: compute the field's share of the inertia, which now limits the x-free case.

## 5.4 Experiments

Full table with sources: `audit/2026-12-31-observable/experiments.json`.

| Rank | Experiment | Can establish | Needs |
|---|---|---|---|
| 1 | Future e⁺e⁻ at 340 to 365 GeV | the ring pattern | 300 photons per level: about 0.09 fb in five years at the [design luminosity](https://arxiv.org/pdf/2505.00272) |
| 2 | CMS, ATLAS Run 3 | existence of a level | 72 pairs in 450 fb⁻¹: 0.16 fb after selection |
| 3 | High-luminosity LHC | existence | 196 pairs: 0.07 fb |
| 4 | Heavy ions | possibly unsuppressed production | a rate calculation first |
| 5 | LHCb Run 3 | nothing for a neutral unseen ring | a tag |
| 6 | Belle II | excluded by report 4 | |
| 7 | CMS 2016 open data | method tests only | not independent of a published result whose counts were seen |

**Next independently eligible data:** the first public Run 3 spectra of soft same-flavour pairs with missing momentum. I found none on 2026-12-31. CMS 2017 and 2018 data were not in the open-data portal that day, and they are part of the published result.

## 5.5 Tests done

**F1 (known resonances as bare states): rejected**, by the frozen rule. In 8.2 million pairs from 12 files opened under Protocol C, E² = M² + κp² gives κ − 1 = (−0.4 ± 0.7)e-6 for J/ψ, (−7 ± 8)e-6 for Υ(1S), (−0.2 ± 5)e-4 for Z. The computed bare states have κ from −0.03 to 0.49. This was expected from relativity and is not evidence for anything else. The simple peak model fits the most populated bins badly (χ² 764 for 50 bins); the 0.2% scale error per bin covers the effect on the position.

**F2 (limits, not blind).** At most 24 to 30 pairs per level for end points of 8 to 40 GeV and up to 67 at 3 GeV, 95% CLs, against 31 to 38 expected; 0.17 to 0.22 fb after selection. The counts were seen before the freeze, so no significance is quoted.

## 5.6 Empirical significance

**No observable of this programme has an empirical significance above zero.** None has been tested on eligible data. The historical √6 map stays rejected.
