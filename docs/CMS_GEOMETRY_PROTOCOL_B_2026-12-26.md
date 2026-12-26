# Protocol B: statistical rules for unopened CMS data (frozen before access)

Date: 2026-12-26. Committed and pushed **before** any of the twelve files below, or any measured value of the published cross
section, was read. `audit/2026-12-26-geometry/protocol_b_hashes.json` holds SHA-256 of this file, the code and the inputs.
The evaluation is run **once**. A crash or a format error may be repaired only if no result was printed, and is disclosed.

## What can and cannot be concluded

The geometric assignment already failed G1 to G4 of Protocol A. Whatever happens here, "independently predicted" (which needs
G1, G2, G3 and G6) can no longer be reached for this assignment. Protocol B decides three other things: whether the residual
recurs, whether a wave remains when the background comes from detector simulation and control data, and whether the geometric
wave or line adds predictive information (G6).

## Data

* CMS open data DoubleMuon Run2016H (record 30555) and Run2016G (record 30522). The four historical files were excluded; the
  first six of each period in order of SHA-256(file name) are used: `protocol_b_files.json`. A search of every branch of the
  author's repositories available here found no earlier use of them.
  These are new *files*, not a new detector, and the same data-taking periods. All entries are read, plus the first 100,000 entries
  separately for the historical pipeline. Luminosity certification, tight ID, pT >= 4 GeV, |eta| <= 2.4 as before.
* Published CMS d sigma/dm at 13 TeV, dimuon channel (arXiv:1812.10529, Table 3), unfolded. The PDF was downloaded and hashed; only
  bin edges, table layout and the table of relative systematic uncertainties were displayed (measured digits masked).
  It is a published result, so "unopened" here means only that this analysis had not looked at it.

## Frozen quantities

k0 = 7.025825825825827, phi0 = -0.2313916852932179. Geometric frequency (Protocol A) 7.919, free phase; predicted rest energy of
Upsilon(1S) 2.425 GeV. Size of the historical residual expressed as a multiplicative wave: 12.3% (four opened files, all entries).

Background "conventional": `[a DY + b HF] exp(P_d(ln m))`, 12 to 120 GeV without 80 to 100 GeV; Mu17/Mu8 triggers, pT > 20/10 GeV, relative
isolation < 0.15; DY from CMS simulation, its pair-pT spectrum corrected with the Z peak of the *development* files; HF from anti-isolated
muons. Systematic error 3% on any fractional amplitude (spread between pT thresholds in the development files, where 25/15 GeV gave +3 to +4.5%).

## Endpoints and decision rules

| | Question | Rule |
|---|---|---|
| P1 | Does the frozen wave recur in the historical degree-7 pipeline? | amplitude z > 5 in at least 10 of 12 files (first 100,000 entries) |
| P2 | Does a wave survive the conventional background? | *supported* if, for all d = 1 to 4, amplitude/total error >= 5 and amplitude >= 6.15%; *historical size excluded* if (12.3% - amplitude)/total error >= 3 for all d; otherwise inconclusive |
| P3 | Is the apparent wave itself predicted by conventional physics? | locked amplitude from a degree-7 polynomial fit agrees within 5 percentage points with that of the conventional model fitted to the development files |
| P4 (G6) | Does the geometric wave improve prediction? | shapes fitted to the development files, only the total adjusted: deviance lower by > 9 **and** better than 95% of control frequencies 3.1 to 20 treated the same way |
| P5 | Is there a line at the predicted rest energy 2.425 GeV? | z >= 5 over a cubic background, 2.05 to 2.85 GeV |
| P6 | Does the unfolded cross section contain the wave? | as P2 with d = 1 to 3 and the published errors |

P1 to P3 test the empirical wave, P4 and P5 the geometry. Expected from development: P1 recurs, P2 excluded, P3 predicted, P4 no information,
P5 no line. P6 has no expectation from data; synthetic spectra with 4% errors give an error of 1.8% on the amplitude.

## Development record

* The control comparison in P4 was first coded with linearized fits for the controls and a full fit for the geometric wave. A rehearsal on
  opened files (H1+G1 to H2+G2) showed that this favoured the geometry; both now use the same fit.
* A first detector-constrained model without trigger and plateau requirements did not describe the data and was dropped. The pair-pT
  correction was added because the uncorrected simulation missed the 25 to 40 GeV region; it uses only 80 to 100 GeV data.
* An earlier idea that the frequency 7.03 is set by the polynomial degree was tested and is wrong for degrees 5 to 7.
