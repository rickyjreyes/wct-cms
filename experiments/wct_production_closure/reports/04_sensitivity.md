# 4. What experiments can say

Code: `rates.py`, `sensitivity.py`, `scales.py`, `identity.py`. Numbers: [production/](../../../audit/2026-12-31-production/production). Statistics were frozen in [Protocol G](PROTOCOL_G.md). No observed dataset was opened; published limits are used as published.

All of this assumes integer charge for the wave's quantum σ. Without a charge there is nothing to see at a collider.

## 4.1 The charged quantum σ^±

A stable spin-0 particle of charge 1, made in pairs at the rate of [section 1.3](01_production.md).

**Already excluded: m below 0.51 TeV.** CMS excludes a pair-produced stable singlet scalar up to [0.51 to 0.52 TeV](https://arxiv.org/abs/2410.09164). My cross-section at that mass gives 18 to 20 pairs in their data, so their limit corresponds to an acceptance of 0.15 to 0.17. That number is inferred, not theirs.

| Machine | Excluded up to (95%) | Found at 5σ up to |
|---|---|---|
| LHC Run 2+3, 450 fb⁻¹ | 0.70 to 0.90 TeV | 0.57 to 0.74 TeV |
| HL-LHC, 3 ab⁻¹ | 1.00 to 1.23 TeV | 0.83 to 1.05 TeV |
| FCC-hh, 30 ab⁻¹ | 5.2 to 6.6 TeV | 4.2 to 5.5 TeV |
| CLIC, 3 TeV | 1.50 TeV | 1.49 TeV |
| Muon collider, 10 TeV | 4.96 TeV | 4.92 TeV |
| e⁺e⁻ up to 1 TeV | nothing beyond the present limit | |

Ranges: acceptance 0.15 (as now) to 0.6. Background 0.5 ± 0.25 events per mass window, 12 windows, K = 1.2 ± 15% for protons. A claim needs 10 counts, or 9.2 expected signal events.

**Is it this model?** Finding σ would not show it. The rate, the angular distribution and the lifetime are those of any stable singlet scalar, for example a right-handed stau. Spin 0 against spin ½ takes 33 to 69 events from angles alone; the rate settles it sooner, since spin ½ is at least four times more abundant.

## 4.2 Ring pairs

Mₙ ≥ 3.5 n m and m > 0.51 TeV give **2Mₙ > 3.6 TeV × n**.

| Machine | Largest n | Ceiling on ring pairs from one photon or Z |
|---|---|---|
| e⁺e⁻ up to 3 TeV | none | 0 |
| LHC Run 2+3 | 3 | n = 3: 10⁻⁴; n = 2: 16 to 26; n = 1: 10⁵ |
| HL-LHC | 3 | n = 3: 0.002 to 0.003; n = 2: 160 to 270 |
| FCC-hh | above 10 | n = 4: 6 × 10⁶; n = 10: 5000 |

The ceiling is unitarity only. It says "at most", never "expected". It covers production by one photon or Z; two-photon and strong-field production are limited by the threshold alone.

States with one or two turns have no ring vibrations to speak of. **So the LHC cannot show the ring pattern, at any luminosity, if the charge is an integer.** At a 100 TeV machine the pattern is open kinematically, but the rate cannot be predicted (Theorem 3).

## 4.3 The earlier 5σ projections

The previous study asked for 72 soft pairs in 450 fb⁻¹, or 300 photons per level at an e⁺e⁻ machine at 365 GeV. Those counts were what a claim would need, not what the action delivers. Now:

| Projection | Ring needed | Quantum that must come with it | Verdict |
|---|---|---|---|
| 300 photons per level, e⁺e⁻ 365 GeV, n = 6 to 10 | below 182 GeV | charged, stable, below 5 to 9 GeV | **withdrawn**: excluded for integer charge, [OPAL](https://arxiv.org/pdf/hep-ex/0305031) |
| same, n = 1 | below 182 GeV | below 52 GeV | **withdrawn**, same reason |
| 72 soft pairs, LHC, n ≥ 4 | below 6.8 TeV | below 0.49 TeV | **withdrawn**: excluded by CMS |
| level energies of a few GeV | | | **withdrawn**: with m > 0.51 TeV the lightest rings have levels of 16 to 270 GeV |

The old statistics are correct as statistics. What fails is the assumption that rings light enough could exist.

## 4.4 Scales the action now allows

At the lightest point of the scan (s = 1.8, m₂ = 0.9, g = 6.3) with m = 0.51 TeV, in thin-ring order (tens of percent at n = 4):

| n | M | E(2⁺) | E(2⁻) | E(3⁻) | E(3⁺) | lifetime of 2⁺, of 2⁻ |
|---|---|---|---|---|---|---|
| 4 | 7.2 TeV | 86 GeV | 110 GeV | 239 GeV | 267 GeV | 1.5 × 10⁻²⁰ s, 4 × 10⁻²³ s |
| 6 | 10.9 TeV | 40 GeV | 51 GeV | 108 GeV | 121 GeV | 2 × 10⁻¹⁹ s, 2 × 10⁻²² s |
| 10 | 18.1 TeV | 16 GeV | 20 GeV | 42 GeV | 46 GeV | 3 × 10⁻¹⁸ s, 2 × 10⁻²¹ s |

Everything scales with m. All levels here lie below m, so they decay by photons and lepton pairs, promptly, with no displaced vertex.

## 4.5 Can the coupling-free relations identify a ring?

The two relations of [report 2](02_electromagnetic.md) need four level energies and no other input.

Chance that four unrelated levels satisfy both relations as well as a typical true ring does, at x = 0 (`identity.py`):

| energy resolution per level | n = 6 | n = 10 |
|---|---|---|
| 0.1% | 2.5 × 10⁻⁴ (3.5σ) | 5 × 10⁻⁵ (3.9σ) |
| 0.3% | 3.7 × 10⁻⁴ (3.4σ) | 1.4 × 10⁻⁴ (3.6σ) |
| 1% | 1.0 × 10⁻³ (3.1σ) | 8 × 10⁻⁴ (3.2σ) |
| 3% | 6.8 × 10⁻³ (2.5σ) | 6.5 × 10⁻³ (2.5σ) |

At x = 1 the values are the same within 25%. "Unrelated" means: levels drawn log-uniformly, 2⁻ within a factor 2 of 2⁺ and the three-wave levels 1.5 to 6 times as high. Another prior gives another chance.

One ring is therefore not enough for a 5σ identification. Two rings with n = 6 and 10 give 4.8σ at 1% resolution and 5.3σ at 0.3%.

## 4.6 What is special to this model

| Prediction | Shared with |
|---|---|
| σ pairs: rate, sin²θ, β³ | every stable charged singlet scalar |
| two relations between four levels | every thin, neutral, tension-free ring with a current, whatever makes it |
| rings only as n with −n | every conserved topological number |
| levels ∝ 1/n², Mₙ ∝ n | current rings with fixed pitch |
| **Mₙ > 3.5 n m together with a charged scalar of mass m** | this action |

**The model-specific link needs both objects.** To falsify the model with integer charge: find a ring family at mass Mₙ and exclude stable charged scalars up to Mₙ/(3.5 n). To confirm it: find both.
