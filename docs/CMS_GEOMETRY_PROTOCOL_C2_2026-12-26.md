# Protocol C, stage 2: the full historical selection, and a corrected cross-section test (frozen before access)

Date: 2026-12-26. Committed and pushed before any of the twelve files below, or any measured value of the dielectron table, was read.
`audit/2026-12-26-geometry/protocol_c_hashes.json` holds the SHA-256 of this file, the code and the inputs. **One** evaluation:
`protocol_c.py evaluate`. A crash may be repaired only if no result was printed, and is disclosed. Protocols A and B keep their verdicts.

## Data

* DoubleMuon Run2016H and Run2016G: positions 7 to 12 of each period in the hash order of Protocol B (`protocol_c_files.json`). All entries.
  New files of the same detector and data-taking periods, not a new experiment.
* Dielectron d sigma/dm, 13 TeV, Table 4 of arXiv:1812.10529. Bin edges and layout were seen, every digit masked. It is a different detector
  channel, but shares luminosity, theory corrections and simulation with the dimuon table already opened.

## Method for the dominant, non-isolated component

For every pair, exactly, 2 ln m = ln 2 + y + v with y = ln(pT1 pT2), and v = ln(cosh d_eta - cos d_phi) up to the muon mass. Thresholds, trigger
turn-ons and momentum spectra act on y, angular acceptance on v. A mass wave acts on y + v. The model

    ln N(y, v) = a(y) + b(v) + sum c_pq P_p(y) P_q(v),  p, q >= 1, p + q <= D

leaves a and b free in every bin of width 0.05 and contains no oscillation in mass. It is fitted to same-sign pairs (no resonance or single
quantum state can produce them), to all opposite-sign pairs (the historical selection) and to the non-isolated opposite-sign pairs. Primary: 4 to 75 GeV,
D = 4, resonance windows cut out. Variants: 4–75, 4–60, 12–75 GeV times D = 2 to 6. The pairs reweighted to this model then pass through the
*historical* degree-7 pipeline, file by file (the robust fit is unstable on pooled files: its clipping rejects the low edge).

Limits known in advance: chi2/ndf is 3 to 10, so the plane is smooth only to the per-cent level; errors are scaled with the dispersion and 2%
systematic error is added (spread of the variants in development: 0.6 to 1.3%). Pairs below 4 GeV, in the windows and above 75 GeV keep their data
weight. Mixed events use muons of different events with the momentum spectrum and trigger class of each pair kept.

## Endpoints

| | Question | Rule |
|---|---|---|
| Q1 | Mass wave in the full historical selection, in same-sign pairs, in non-isolated pairs? | *supported*: amplitude/error >= 5 and >= 6.15% in all 15 variants; *historical size excluded*: (12.3% - amplitude)/error >= 3 in all 15; else inconclusive |
| Q2 | Does a model without mass structure reproduce the historical wave? | median over files: locked amplitude of model and data within 4 points **and** correlation of residuals >= 0.85, for both charges |
| Q3 | Could the method see a wave? | 12.3% wave injected in the pairs is recovered as 10 to 15%; otherwise Q1 is void |
| Q4 | Mixed events | descriptive |
| Q5 | Isolated pairs with the ratio of the simulated samples free (20% prior) | as Q1 for d = 1 to 4, 3% systematic error |
| Q6 | Do the frequencies of stage 1 improve prediction? | amplitude and phase from the opened files; chi2 gain in the new files > 9 **and** better than all but 5%/16 of the control frequencies 3.0 to 20.0, treated alike |
| Q7 | Do collective level sequences of stage 1 describe peaks in the spectrum? | four levels at a free common scale, widths 3% and 10%; gain > 9 **and** better than all but 5%/24 of 400 random level sets |
| Q8 | Dielectron cross section | dressed leptons (dR < 0.1) from CMS simulation, sample ratio free with 20% prior, d = 1 to 3; described if p > 0.01 for all d; then as Q1. Primary with the Z bins, secondary without |

"An independent geometric component survives" requires Q6 or Q7 in the full selection *or* the isolated sample, with the isolated sample not contradicting it.
"Conventional physics and detector effects explain the recurrence" requires Q1 excluded, Q2 reproduced (both charges), Q3 valid, Q5 excluded.

## Development record

* Opened data only: 16 files, dimuon table. Expected: Q1 excluded, Q2 reproduced, Q3 valid, Q5 excluded, Q6 and Q7 none; no expectation from data for Q8.
* Corrections since Protocol B: (i) dressed leptons replace the hard-process mass (Protocol B, P6) and the fitted mixture used post hoc; (ii) the ratio of the
  simulated samples is a nuisance. On the opened dimuon table: chi2/ndf 4.0/15, 4.0/14, 4.0/13 and ratio 0.98 +- 0.05 without any radiation parameter; the table's errors are
  conservative (p = 0.99). With the Z bins 5.6/20.
* If the dielectron errors are twice those of the dimuon table, Q8 without the Z bins cannot reach 3 sigma. This is why the version with Z bins is primary.
* Rehearsal (Protocol B files, first half as training): `development/rehearsal_c.json`. In the plane every control frequency gains because of the per-cent
  misfit; only the rank among controls is informative there.
