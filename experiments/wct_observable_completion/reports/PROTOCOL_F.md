# Protocol F: end points and photon boxes of a relativistic ring

Frozen on 2026-12-31, before the scripts below were run on any observed data. The commit that adds this file is the freeze. Hashes: `audit/2026-12-31-observable/protocol_f_hashes.json`.
Earlier protocols (A to E), their files and their verdicts are unchanged. The historical √6 map stays rejected.

## 1. What is fixed

One theory (`tied_string.py`: Lorentz invariant, second order in time, positive energy) has a stable neutral ring at rest. Its lowest levels are

| level | J^P | energy | photon | pair-mass spectrum per ln m |
|---|---|---|---|---|
| in-plane, 2 waves | 2⁺ | E | E2 + M3 | (7/39) y^{3/2}[(4y−3)² + 6(1−y)] + (32/39) y^{7/2} |
| out-of-plane, 2 waves | 2⁻ | √(5/3) E | M2 | y^{5/2} |
| in-plane, 3 waves | 3⁻ | 2√2 E | E3 + M4 | (5/8) (16/25) y^{5/2}[(1 − 9y/4)² + (3/4)(1−y)] + (3/8) y^{9/2} |
| out-of-plane, 3 waves | 3⁺ | √10 E | M3 | y^{7/2} |

with y = 1 − m²/(level energy)², times the lepton threshold factor. Allowed theory error of the ratios: 0.5%, 1.5%, 1.5% (rings of 10 turns or more).
**Free:** E, and four yields ≥ 0. **Not derived:** the yields. A search can therefore find or limit the pattern; the absence of a signal cannot falsify it.

## 2. Tests run now

**F1, momentum dependence of known resonances.** Data: 12 CMS files (Run2016H 06–11, Run2016G 06–11 dimuon extracts) already opened under Protocol C. No reserved file is touched.
Script `momentum_test.py`, constants as committed: windows, momentum bins 20–40–60–90–130–200–400 GeV, at least 1000 pairs per bin, 0.2% scale error per bin.
Hypothesis tested: J/ψ, Υ(1S) and Z are three different confined states of the bare preferred-frame action. Rule: it is rejected if |κ−1| + 5 sd < 0.01 for all three.
The outcome expected from known physics is rejection. It closes a mechanism; it is not evidence for anything else.

**F2, limits on ring pairs.** Script `pair_limits.py`, CMS SUS-18-004 Table 4.
**This is not blind.** While I was reading the layout of the table, a filter meant to hide the observed row failed, because the observed counts are a column. I saw them before this freeze.
So F2 gives 95% CLs upper limits only. No p-value or significance from this table may be quoted, for or against the ring.

## 3. Prospective test F3

Data: the first public pair-mass spectra of soft same-flavour lepton pairs with missing momentum from LHC Run 3 (13.6 TeV), CMS and ATLAS separately. None was public in the searches made on 2026-12-31. Run 2 spectra are excluded because they are published and, for CMS, seen.
1. Background, its errors and their correlations: as published by the experiment before unblinding, plus a free smooth factor 1 + a₀ + a₁t + a₂t², each a with a 10% constraint, t linear in ln m.
2. Statistic: q = 2 × (best ln L with four yields ≥ 0 and E scanned over 2–40 GeV in 61 steps − best background-only ln L).
3. Global p-value: weighted toys as in `ring_statistics.tail`, rebuilt for the published binning. The number of end points tried is inside the scan.
4. Existence claim: global p < 2.9e-7 in one experiment, or 1.3e-3 in both at the same E within 10%. Evidence: p < 1.3e-3.
5. **An existence claim is not a claim for the ring.** That needs the relation probability `photon_boxes.relation` with the measured ratio errors: p < 2.9e-7.
6. Both experiments' results are kept, whatever they are.

## 4. What will not be done

No reserved CMS file is opened: the pattern needs missing momentum and soft pairs, which those dimuon files do not provide, and nothing here predicts their spectrum.
No particle is assigned to a ring. No rate is quoted as predicted. Constants above will not change after the freeze; corrections would be added as a dated amendment.
