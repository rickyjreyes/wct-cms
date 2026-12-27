# Can geometric rest energy and spectral winding predict the CMS dimuon structure? Statistical report

Date: 2026-12-26

## Answer

**No, not with the assignments tested.** The geometric calculation misses the frequency (7.92 against 7.03), the absolute rest energies (3 to 6 times too low), their ratios and
the phase, and it adds nothing to the prediction of new data. The CMS residual itself is real and repeats in all 12 new files. With a background built
from detector simulation and control data the frozen wave has an amplitude of 0.4 ± 0.4 (stat) ± 3 (syst) % in isolated muon pairs, against 12.3% in the historical residual.

| | Question | Result | Rule (frozen) |
|---|---|---|---|
| P1 | Does the frozen wave recur in the historical pipeline? | **recurs**, 12 of 12 files, z = 8.6 to 12.1 | z > 5 in ≥ 10 |
| P2 | Does it survive a simulation-based background? | **historical size excluded**, amplitude −0.1 to +0.4%, 3.9σ below 12.3% | ≥ 3σ for d = 1 to 4 |
| P3 | Does conventional physics give the same polynomial misfit? | **yes**, 31.1 ± 0.8% in data, 33.5% predicted | within 5 points |
| P4 | Does the geometric wave (k = 7.92) improve prediction? | **no**: 27.5% of arbitrary frequencies do at least as well; best is k = 5.2 | better than 95% |
| P5 | Is there a line at the geometric energy of Υ(1S), 2.425 GeV? | **no**, z = −0.1; yield (−0.5 ± 3.9)·10⁻⁴ of the J/ψ | z ≥ 5 |
| P6 | Is the wave in the unfolded CMS cross section? | **inconclusive**: the frozen template did not describe the data | as P2 |

P1 to P6 come from one evaluation under [Protocol B](CMS_GEOMETRY_PROTOCOL_B_2026-12-26.md). The geometric part ([derivation](CMS_GEOMETRY_DERIVATION_2026-12-26.md), Protocol A) is
retrospective: k0 and the quarkonium masses were known.

## 1. Historical evidence, reproduced

k0 = 7.025825825825827 and φ0 = −0.2313916852932179 are unchanged. The first 100,000 entries were read again from the public files; all four histograms equal the archived ones bin by bin.

| File | Statistic published | Recomputed (same definition) | Locked amplitude | Best free k (degree 7) |
|---|---:|---:|---:|---:|
| H1 discovery | 75.7616 | 75.7612 | 0.751 | 7.04 |
| H2 replication | 118.915 | 118.941 | 0.939 | 6.59 |
| G1 cross-period | 115.892 | 115.881 | 0.927 | 7.38 |
| G2 phase-locked | 126.283 | 126.275 | 0.971 | 7.35 |

Locked amplitude against the degree of the polynomial background:

| Degree | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H1 | 0.79 | 0.80 | 0.75 | 0.48 | 0.37 | 0.36 | 0.02 | 0.01 |
| H2 | 1.02 | 1.02 | 0.94 | 0.64 | 0.36 | 0.35 | −0.04 | −0.01 |
| G1 | 0.94 | 0.96 | 0.93 | 0.36 | 0.25 | 0.23 | 0.03 | −0.04 |
| G2 | 0.98 | 0.98 | 0.97 | 0.45 | 0.31 | 0.36 | −0.03 | 0.02 |

Successes and failures already on record, all kept:

* H2, G1 (frozen frequency) and G2 (frozen frequency and phase) passed their tests.
* The September audit found that waveless smooth spectra exceed the observed pair score in 36 to 44% of trials: Category C, significance depends on the background.
* 4 of 50 robustness rows had no positive amplitude.
* The frozen transfer to LHCb gave zero amplitude (p = 1).
* ATLAS V6.1 closed without a qualifying background (section 2).

**With all entries of the four files** (20 times the data) the amplitude grows as expected for a fixed shape (Q about 3000), but the best k differs: 7.16, 7.04 in H and 7.36, 7.37 in G at
degree 7, and 7.04 to 7.44 over degrees 5 to 7. The spread is much larger than the statistical error. No single frequency describes it.

## 2. Why V6 failed

V6 is the ATLAS background route, not a CMS measurement. The [public record](CMS_ATLAS_INTEGRATION_20261015.md) is
`V6_FAILED_HIERARCHICAL_ROUTE_CLOSED`: the frozen data-driven background was tried with 1 to 6 components and none met the stability and residual criteria together.
The detailed gate values are in the private ATLAS repository and are not copied here.

The cause is the one measured in section 4. A background learned from the same spectrum must be rigid to be stable, and then it does not describe the data; made
flexible enough to describe the data, it is no longer determined and absorbs the wave. V6 stopped before the CMS frequency was tested. It is **no evidence for or against a wave in ATLAS**. None
of the follow-ups forbidden by its closure (relaxed thresholds, more components, redraw, V7, target test, holdout) was done.

## 3. Detector-constrained background

`[a DY(m) + b HF(m)] · exp(P_d(ln m))`, 12 to 120 GeV without 80 to 100 GeV.

* **DY**: CMS simulation (records 35633 and 35671, 22.4 and 15.5 million events) with the same reconstruction, trigger, plateau (pT > 20/10 GeV) and isolation cuts.
  The pair-pT spectrum is corrected with the data/simulation ratio at the Z peak, a region the fit does not use.
* **HF**: opposite-sign pairs in the anti-isolated sideband of the same files.
* **P_d**: low-order correction, d = 1 to 4.

On the development files this gives χ² = 192/175 with one shape parameter; without the pair-pT correction it was 450/175. On the new files χ² = 213/175 to 198/172 (p = 0.03 to 0.08): acceptable, with visible imperfections of a few percent.

## 4. Identifiability, power and false positives

200 simulated spectra per point, generated with no wave or with a known one (development files, spectrum of the d = 2 fit):

| Background in the fit | χ²/ndf on data | Sensitivity kept | Injected 0 → recovered | Injected 12.3% → recovered | False positives at 1% |
|---|---:|---:|---:|---:|---:|
| Simulation-based, d = 1 | 1.10 | 72% | 0.1% | 12.2% | 0.00 |
| Simulation-based, d = 2 | 1.07 | 72% | 0.0% | 12.2% | 0.01 |
| Simulation-based, d = 3 | 1.01 | 72% | 0.0% | 12.1% | 0.00 |
| Polynomial, degree 7 | 39 | 34% | **33.5%** | 47.1% | **1.00** |
| Spline, 8 intervals | 8.8 | 4% | −165% | −154% | 1.00 |
| Spline, 16 intervals | 1.4 | < 1% | no information (error 262%) | | 0.54 |

* Power of the simulation-based fit for a 2% wave: 97% (statistical errors only).
* Its false-positive rate stays near or below 1% because the quoted error includes the simulation statistics.
* Analytic γ*/Z formula times a polynomial (no detector): χ²/ndf from 12 to 235. A resonance formula without the detector is not a usable background here.
* "Sensitivity kept": error on the wave with a known background divided by its error in the fit.

A degree-7 polynomial cannot follow trigger thresholds, falling Drell–Yan and the Z tail together. In isolated pairs its residual is wave-like, and the waveless model gives the same residual (correlation 0.96, figure 2).
**This shows the mechanism, not the historical wave itself:** in isolated pairs the maxima lie near 20 and 42 GeV, not at the historical positions.

## 5. Prospective evaluation

Twelve files (six each of Run2016H and G) chosen by a hash rule, never analysed before in any repository available here. Protocol, code and file list were pushed in commit
`a7142fe5f9537be94446e97e48f8df4c7b39fa59` before access; hashes in `protocol_b_hashes.json`. Result unmodified in `prospective/result.json`, commit `3ec0d8c`. 17.2 million entries, 392,657 isolated pairs in the fit range.

They are new files from the same detector and periods, not an independent experiment. One deviation: the first extraction stopped on a relative output path before any result existed; it was rerun with an absolute path and no code change.

P4 needs care. The geometric wave does lower the deviance by 39, more than the threshold of 9. But so do many others: the median arbitrary frequency gains 15, the best (k = 5.2) gains 139, a 24-interval spline gains 447. The gain reflects remaining imperfections of the simulation, which are broad, and not the geometry. The control rule was in the protocol for this reason.

## 6. Post-hoc checks (no verdict changed)

* **P6 explained.** The published mass uses leptons "dressed" with photons within ΔR < 0.1; the frozen template had no radiation. That was an error in the observable mapping. With a mixture of the hard-process and after-radiation spectra (one extra
  parameter) χ² falls from 199/15 to 4.3/14 and the locked amplitude is −2.6 ± 2.4%. The low χ² reflects correlated published errors treated as independent. A repeat with this mapping frozen on other data would be needed to count it as a test.
* **How far P2 reaches.** Isolated pairs are only 13% of the historical selection in the fit range, 4% at 12 to 30 GeV. P2 excludes the wave in Drell–Yan pairs, not directly in the other 87%, mostly heavy flavour.
* **Non-isolated pairs.** In the ratio of opposite- to same-sign pairs, thresholds largely cancel. The locked amplitude there is −1.2 to −1.8 ± 0.5% (anti-isolated, 12 to 120 GeV) and −2.4 to −3.3% (12 to 60 GeV). A 12% wave
  confined to opposite-sign pairs is not present. The historical wave is therefore common to both charges, as expected for thresholds and acceptance. A wave physically present in both charges would cancel and is not excluded.
* **pT thresholds.** With 25/15 GeV instead of 20/10 GeV the amplitude is 2.9 to 4.0 ± 0.8%. It follows the thresholds, which the 3% systematic error is meant to cover. This is the weakest point of P2.
* **Cross sections of the simulation.** 18610 and 6077.22 pb are commonly used values that could not be confirmed from a primary source. The data prefer their ratio: changing it by ±10% raises χ² from 213 to 258 or 280. The exclusion stays ≥ 3.0σ for changes up to ±20%.

## 7. What was wrong along the way

* The idea that 7.03 is set by the degree of the polynomial is **false** for degrees 5 to 7.
* An early claim that Drell–Yan simulation alone reproduces the historical wave did not survive another normalization and was withdrawn.
* A first detector-based background without trigger requirements did not fit and was dropped.
* The first version of the P4 control comparison favoured the geometry; found in rehearsal and fixed before the freeze.
* The charge-density variant had a coding error (9.19, corrected 8.81); it fails either way.

## 8. Separation of the three questions

| | Status |
|---|---|
| Statistical recurrence | **Established** for the degree-7 procedure: 16 of 16 files |
| Physical interpretation as a geometric spectrum | **Not supported**: G1 to G6 all fail |
| Detector and background origin | **Favoured**: seen in both charges, moves with selection, absent once detector and thresholds are modelled. The exact mix of thresholds and heavy flavour in the historical selection is not simulated, so its origin is not fully reconstructed |

## 9. A prediction to test next

Stated now, for CMS data of another year or for ATLAS, whichever is opened first:

1. Geometry as assigned here: continuum pairs carry no wave; no line at 2.42 GeV. Conventional physics says the same, so agreement would not support the geometry.
2. Empirical: with a degree-7 polynomial the residual appears again, and its best frequency shifts by more than its statistical error when the trigger thresholds change. With a simulation-based background |amplitude| < 6% at k0, φ0.
3. A geometric claim would need, before looking: a carrier curve for continuum pairs, a rule for n, and absolute energies within 10%. None exists today.

## 10. Reproduce

```
pip install -e .[dev]                                                      # analysis of the stored histograms needs no network
python experiments/wct_geometry/run_geometry.py                            # geometry.json
python experiments/wct_geometry/study.py 200                               # development/study.json
python experiments/wct_geometry/history.py                                 # history/history.json
python experiments/wct_geometry/prospective.py evaluate $PWD/audit/2026-12-26-geometry/prospective PAPER.txt OUT.json
for s in reach nonisolated density_erratum; do python experiments/wct_geometry/$s.py; done
python experiments/wct_geometry/posthoc.py PAPER.txt
python experiments/wct_geometry/figures.py PAPER.txt
```

PAPER.txt is `pdftotext -layout` of arXiv:1812.10529 (SHA-256 of the PDF `1dec6d7c…f9da`). Extraction from the public files: `fetch.py`, `extract.py`, `generator.py` (needs `aiohttp`, `requests`). The remote files were read by branch, so their
Adler-32 checksums were not verified; names, sizes and entry counts are stored. `verification_receipts.json` lists commits, versions, tests and SHA-256 of every result. Simulation files: the first 34 (M-10to50) and 10 (M-50) of `mc_*.json`; hard-process histograms use 0–3 and 0–1, radiation histograms 0, 4, 5 and 0, 1, 2 (first 700,000 entries).

Figures: `audit/2026-12-26-geometry/figures/`. 1 geometry, 2 residuals, 3 recurrence, 4 sensitivity, 5 unfolded cross section.

## Addendum, same day

The complete manuscript, the non-isolated 87% of the historical selection, geometries beyond the circle and a corrected cross-section test are treated in
[the Protocol C report](CMS_GEOMETRY_REPORT_C_2026-12-26.md). No verdict above is changed. It supersedes two open points of this report: the last row of section 8 (origin not fully
reconstructed) and the remark that a wave common to both charges is not excluded.
