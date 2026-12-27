# Origin of the CMS dimuon recurrence: full selection, general geometries, corrected cross section

2026-12-26. Protocol C, [stage 1](CMS_GEOMETRY_PROTOCOL_C1_2026-12-26.md) (geometry, commit `457e209`) and [stage 2](CMS_GEOMETRY_PROTOCOL_C2_2026-12-26.md) (data, commit `b679a8b`), both pushed before their results existed.
Verdicts of the historical analyses and of Protocols A and B are unchanged.

## Answer

**The recurrence comes from the muon momentum distribution, with its thresholds, and pair kinematics passed through a rigid degree-7 background, not from a wave in the pair mass.** A model that contains no structure in mass reproduces the historical residual, in opposite-sign pairs
and in same-sign pairs, where no resonance or single quantum state can contribute. A real wave of the historical size would have been seen and is absent.

**No independently predicted geometric component survives.** None of 16 frequencies and 12 level sequences from geometries beyond the circle predicts the new data better than arbitrary ones. This does not refute the general framework: as it stands, it does not predict
a CMS spectrum, because nothing in it selects the curve, the modes or the observable.

| | Question | Result | Frozen rule |
|---|---|---|---|
| Q1 | Mass wave in the full historical selection? | **historical size excluded**: opposite sign +0.7 ± 0.2%, same sign +0.1 ± 0.2%, non-isolated −0.3 ± 0.2% (± 2% syst.), against 12.3% | ≥ 3σ in all 15 fits; smallest 5.0σ |
| Q2 | Is the historical wave reproduced without mass structure? | **reproduced**: same sign 9.3% (data 9.6%), correlation 0.97; opposite sign 9.6% (data 11.2%), correlation 0.94 | within 4 points, ≥ 0.85 |
| Q3 | Could a wave be seen? | **yes**: injected 12.3%, recovered 12.3% in both charges | 10 to 15% |
| Q4 | Pairs of muons from different events | wave of 3.4% with k near 7.5, though no common mass exists | descriptive |
| Q5 | Isolated pairs, simulated normalization free | **historical size excluded**: 0.7 to 1.2 ± 0.5 ± 3% | ≥ 3σ, d = 1 to 4 |
| Q6 | Do geometric frequencies improve prediction? | **none of 16**, in either sample | gain > 9 and top 0.3% of controls |
| Q7 | Do collective level sequences describe peaks? | **none of 12** | gain > 9 and top 0.2% of random sets |
| Q8 | Wave in the dielectron cross section? | **inconclusive**: +0.9 ± 2.6, +0.3 ± 2.7, +1.1 ± 4.0% | exclusion 4.3σ, 4.5σ and **2.8σ**; all three needed ≥ 3σ |

By the protocol's own definition (Q1, Q2, Q3, Q5) conventional kinematics and detector effects explain the recurrence.

![Full selection](../audit/2026-12-26-geometry/figures/fig6_full_selection.png)

## 1. What failed, and what was never tested

| Statement | Status |
|---|---|
| Operator, dilation law, density-weighted identity, conditional phase closure | Mathematics; checked, correct |
| Circular current lines of quarkonium, one mode per state, pair J/ψ–Υ(1S), mass = geometric energy | **Failed** (Protocol A, G1 to G6). This assignment was made in Protocol A, not in the manuscript |
| "Density-weighted curvature gives rest energy" in general | **Not tested by that failure.** It has no CMS prediction until curve, polarization, mode pair and observable map are fixed independently |
| Collective spectral relations (Eqs. 44 to 49) | Fourier identities. They say how a peak moves if a physical model supplies the line positions |
| Molecular predictions, 7 of 8 endpoints | As reported in the manuscript; not rerun here. The physics is conventional rovibrational mechanics, with an independently computed ratio W/B. That is the ingredient missing for CMS |

The same standard was applied here: Q2 predicts the whole collective curve from a model that is fixed without looking at a frequency.

## 2. Geometries beyond the circle

**Equal shapes give nothing new.** For two states whose curves differ only in size, k = 2π/ln(size ratio), exactly, for every torsion, frame weight, polarization and mode (48 numerical cases agree to 10⁻¹¹). The value 7.92 of Protocol A therefore holds for every
pair of similar curves with those sizes, not only for circles. Only a change of *shape* between states can alter it.

**Orbits with strongly varying curvature.** S-state quark orbits from three published potentials, quantized without a free number; the curvature varies by factors of 12 to 1500 along the orbit. Of 120 distinct state pairs, one lies within 5% of 7.026 (Υ(1S)–Υ(3S), Cornell, density
average, 7.15); the other two potentials give 9.1 and 10.1 for it. **No pair passes.** The energies also miss the masses: 0.6 to 0.8 GeV for J/ψ (eigenvalue), 1.7 to 1.9 GeV (density average).

**J/ψ–Υ(1S) is not privileged.** All ten pairs, four frames, two level definitions and the collective maximum were computed. No choice agrees across potentials.

**Collective modes**, lowest two levels:

| System | k | | System | k |
|---|---:|---|---|---:|
| Circle, equal / transverse / longitudinal frame | 13.7 / 11.4 / 18.1 | | Rigid rotor | 11.4 |
| Vortex loop (binormal flow) | **7.013** | | Drop / bubble surface | 9.5 / 10.4 |
| Elastic ring | 6.04 | | Bag, quarks / gluons | 14.0 / 18.3 |
| Closed string / rotating string | 9.1 / 18.1 | | | |

## 3. √6

Impossible for a spin-1 field on a circle, but **possible in general**, and there are natural exact cases:

* *Vortex loop.* A closed curve moving with velocity κB has modes ω ∝ n√(n² − 1). The first two nonzero ones have ratio exactly √6, k = 7.0134.
* *Rigid rotor / sphere.* √(l(l+1)) gives √6 for l = 3 and l = 1, but skips l = 2.
* *Ellipses.* Five level pairs of H_γ cross √6 at some eccentricity (0.33 to 0.93), never the lowest pair, whose ratio is at most 1.58.

Why this does not explain the CMS value:

1. The next vortex interval is 1.83, not 2.45. A repeated logarithmic period needs equal intervals (manuscript, Eq. 42).
2. Its frequency scales as 1/size², belongs to the *motion* of the curve and is not an eigenvalue of H_γ. No link to pair masses is known.
3. Among 72 ratios of these systems, a random target is matched to 0.2% with probability 10%, to 1% with 47%. The coincidence was noticed while the list was written, and this was disclosed before the run.
4. The data do not hold the precision: the best frequency is 6.6 in same-sign and 7.2 in opposite-sign pairs. An agreement of 0.18% has no meaning there.
5. In the new files, 36% (full selection) and 24% (isolated) of arbitrary frequencies predict at least as well as 7.013.

## 4. The non-isolated component

For each pair 2 ln m = ln 2 + y + v holds, with y = ln(pT₁pT₂) and v from the angles. Thresholds act on y, acceptance on v, a mass wave on their sum. The fit leaves y and v free in every bin and allows only smooth correlations. It covers 94% (same sign) and 80% (opposite sign) of the
pairs scored in the historical analysis; the rest (below 4 GeV, window edges, above 75 GeV) keeps its data weight.

* If the pairs carried a real 12.3% wave, Q2 would have failed (20.0 against 11.0%, 22.0 against 11.9%).
* *Post hoc:* replacing the momentum part by a smooth cubic removes the locked wave (same sign 9.3 → 0.9%, opposite sign 9.6 → 4.0%). Replacing only the angular part shifts the phase but leaves a residual as large as before. The sharp features of the momentum distribution, which come from the thresholds, are needed for the wave at k0 and φ0.
* *Post hoc:* the model matches the opposite-sign data within 3% from 4 to 70 GeV. At 70 to 75 GeV it is 11% low, the Z tail, which it does not contain. This causes the visible difference above 45 GeV in the figure. With the fit ended at 60 GeV
  (a declared variant) it gives 11.7% against 11.2%, correlation 0.97. Over all 15 variants: 8.0 to 11.8% (opposite sign), 8.5 to 9.6% (same sign).

A wave common to both charges, left open by Protocol B, is now excluded as well.

## 5. Corrected cross-section test

The simulation now uses leptons with photons within ΔR < 0.1 added, as in the publication, from 7.6 million generated events; nothing is fitted for radiation. The ratio of the two simulated samples is free.

* Dimuon table (already opened, so development only): χ² = 4.0/15 instead of 199/15; ratio 0.98 ± 0.05 of the assumed one, which settles the normalization question; amplitude −2.0 ± 2.5%.
* Dielectron table (frozen test): described, χ² = 20.6/20, 19.3/19, 19.3/18. The amplitude is compatible with zero, but the d = 3 error of 4.0% is too large for the rule. **The verdict is inconclusive.** Its median bin error is 9%.

![Cross sections](../audit/2026-12-26-geometry/figures/fig8_dressed_cross_section.png)

## 6. Predictive comparison

χ² change in the new files after training on the opened ones, relative to the conventional model (positive is better, scaled by the dispersion):

| Addition | Historical selection | Isolated pairs |
|---|---:|---:|
| Historical wave, 12.3%, fixed phase | **−4253** | **−655** |
| k = 7.013 (vortex loop, √6) | +76 (rank 36%) | +18 (24%) |
| k = 7.919 (circular quarkonium) | +211 (12%) | +13 (29%) |
| k = 6.043 (elastic ring) | +39 (46%) | +33 (16%) |
| Best arbitrary frequency | +317 (k = 3.0) | +43 (k = 5.0) |

Rank = share of 171 control frequencies that do at least as well; 0.3% was required. Every slow oscillation gains a little because the background model is imperfect by 1 to 3%.

![Prediction](../audit/2026-12-26-geometry/figures/fig7_prediction.png)

## 7. Limits

* A wave of up to about 5.5% at k0 is not excluded in the full selection (95% limit of the least favourable fit).
* The plane model is not a perfect fit (χ²/ndf 2.3 to 8.2). Errors are scaled and 2% is added, from the spread between fits. Free-phase residuals of 1 to 2.5% remain at many frequencies.
* The momentum and angular distributions are fitted, not calculated from QCD. The study shows that no mass structure is *needed*; it does not derive the heavy-flavour spectrum from first principles.
* All event data are from one detector and two adjacent periods. The dielectron table shares luminosity and theory corrections with the dimuon table.

## 8. What would test the framework

A CMS prediction needs, before looking: (1) a dynamical equation that selects the curve and its polarization; (2) a reason why continuum muon pairs, which are not bound, carry its spectrum; (3) absolute energies, not only ratios. A cleaner place to look is a bound system with several
measured levels, as in the molecular study, with the geometry computed first.

## 9. Reproduce

```
python experiments/wct_geometry/general.py OUT.json                         # stage 1
python experiments/wct_geometry/protocol_c.py fetch WORK_FOLDER             # network, about 10 min
python experiments/wct_geometry/protocol_c.py evaluate WORK_FOLDER PAPER.txt OUT.json
cd experiments/wct_geometry; python mechanism.py; python tail.py; python figures_c.py PAPER.txt
```

Results: `audit/2026-12-26-geometry/validation/`. Receipts: `verification_receipts_c.json`.
