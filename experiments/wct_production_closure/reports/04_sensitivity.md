# 4. What experiments can say

Code: `rates.py`, `sensitivity.py`, `scales.py`, `identity.py`. Numbers: [production/](../../../audit/2026-12-31-production/production). Statistics were frozen in [Protocol G](PROTOCOL_G.md). No observed dataset was opened; published limits are used as published.

All of this assumes integer charge for the wave's quantum σ. Without a charge there is nothing to see at a collider.

## 4.1 The charged quantum σ^±

A stable spin-0 particle of charge 1, made in pairs at the rate of [section 1.3](01_production.md).

**Do the published limits apply?**

| Property | σ of this action | CMS, 101 fb⁻¹ at 13 TeV ([paper](https://arxiv.org/abs/2410.09164)) | OPAL, 130 to 209 GeV ([paper](https://arxiv.org/abs/hep-ex/0305031)) |
|---|---|---|---|
| Charge | 1 (assumed) | signal samples have charge 1 | 1, also 2/3, 4/3, 5/3 |
| Lifetime | stable: lightest state with an exactly conserved charge | "we assume a stable τ̃" | longer than 10⁻⁶ s |
| Spin | 0 | 0 | 0 and ½ |
| Representation | singlet, hypercharge 1 (assumed) | right-handed stau is the same; left-handed listed apart | right- and left-handed listed apart |
| Production | photon and Z only | direct pair production listed apart from cascades | s-channel, rate ∝ β³/s |
| Limit that applies | | **0.52 TeV** (ionisation), **0.51 TeV** (mass method), right-handed, direct | **98.0 GeV** |
| Limits that do not apply | | 0.61 to 0.64 TeV (left-handed), 0.85 TeV (cascades), 1.02 and 1.14 TeV (fermions) | 98.5 GeV (left-handed) |

- My rate at the OPAL edge, 0.021 pb at 98 GeV and 206.6 GeV, falls inside their excluded range of 0.005 to 0.028 pb.
- Without Z coupling the CMS limit would move by +2%.
- Between the two: CMS excludes direct staus [below 0.34 TeV](https://arxiv.org/abs/1305.0491) with 7 and 8 TeV data. The lowest mass in their table is 126 GeV. For 98 to 126 GeV I found no tabulated point.
- **Charges other than 1 are not covered.** Scaling the rate alone would give 0.31 TeV for charge 1/3, 0.43 TeV for 2/3 and 0.68 TeV for 2. These are not limits: ionisation, trigger and tracking differ.
- **The limit assumes a point particle up to the pair mass.** It therefore holds for E_U of at least about 4m, where 89% of the rate lies below the cutoff. Counting only that part gives 0.50 TeV. For E_U = 3m it gives 0.45 TeV, for 2.5m 0.36 TeV, and there the remaining particles are slow (β < 0.6), which the trigger dislikes. For E_U < 2m the action predicts no rate and **no limit follows**.

**Reach.** Statistics as frozen. The frozen K = 1.2 ± 15% was too high; the official cross-sections give 1.02 ± 10% ([section 1.6](01_production.md)). Both are shown.

| Machine | Excluded up to (95%), frozen K | same, K = 1.02 | Found at 5σ up to, frozen K | same, K = 1.02 |
|---|---|---|---|---|
| LHC Run 2+3, 450 fb⁻¹ | 0.70 to 0.90 TeV | 0.68 to 0.88 | 0.57 to 0.74 TeV | 0.55 to 0.72 |
| HL-LHC, 3 ab⁻¹ | 1.00 to 1.23 TeV | 0.97 to 1.21 | 0.83 to 1.05 TeV | 0.81 to 1.02 |
| FCC-hh, 30 ab⁻¹ | 5.2 to 6.6 TeV | 5.1 to 6.5 | 4.2 to 5.5 TeV | 4.1 to 5.3 |
| CLIC, 3 TeV | 1.50 TeV | – | 1.49 TeV | – |
| Muon collider, 10 TeV | 4.96 TeV | – | 4.92 TeV | – |
| e⁺e⁻ up to 1 TeV | nothing beyond the present limit | | | |

- Ranges: acceptance 0.15 to 0.6. The CMS limit corresponds to 0.18 to 0.19 with K = 1.02 (0.15 to 0.17 with 1.2). This is inferred from their limit. Their paper gives a cumulative selection efficiency of about 0.6 at 557 GeV before the signal region, and none at 0.5 TeV.
- Background 0.5 ± 0.25 events per mass window, 12 windows. A claim needs 10 counts, or 9.2 expected signal events.
- **Every entry needs E_U of at least about 4 times the mass quoted**: 4 TeV at the HL-LHC, 20 to 26 TeV at FCC-hh. Otherwise the pair rate there is not a prediction of the action.

**Is it this model?** Finding σ would not show it. The rate, the angular distribution and the lifetime are those of any stable singlet scalar, for example a right-handed stau. Spin 0 against spin ½ takes 33 to 69 events from angles alone; the rate settles it sooner, since spin ½ is at least four times more abundant.

## 4.2 Ring pairs: threshold only

No rate is given, because none follows ([section 1.5](01_production.md)). What can be said is where pairs start:

| Assumption on the cutoff | m from data | proved: 2Mₙ above | sampled: 2Mₙ above | proved: closed at 13.6 TeV for | sampled: closed at 13.6 TeV for |
|---|---|---|---|---|---|
| E_U ≥ 4m (σ rate calculable) | 0.50 TeV | 2.0 n TeV | 6.6 n TeV | n ≥ 7 | n ≥ 3 |
| E_U ≥ 3m | 0.45 TeV | 1.35 n TeV | 4.5 n TeV | n ≥ 11 | n ≥ 4 |
| none, point-like limit taken over (frozen) | 0.51 TeV | 0.51 n TeV | 3.6 n TeV | n ≥ 27 | n ≥ 4 |

- **The 3.6 n TeV of the first version mixes a sampled ratio with a limit that is not calculable at the same coupling.** Demanding both at once raises the threshold.
- At an e⁺e⁻ machine of 3 TeV, pairs with two or more turns are closed by proof if E_U ≥ 4m (n = 1 only by the sample).
- States with one or two turns have no ring vibrations to speak of. By the sampled numbers the LHC cannot show the ring pattern. By proof alone it could still reach n = 3 to 6.

The unitarity ceilings frozen in Protocol G are in [sensitivity.json](../../../audit/2026-12-31-production/production/sensitivity.json): for example at most 0.003 pairs with n = 3 at the HL-LHC, and 6 × 10⁶ with n = 4 at FCC-hh. They hold for any completion and use only that one photon or Z carries spin 1. **They are not rates of this model**, and they lie above E_U.

## 4.3 The earlier 5σ projections

The previous study asked for 72 soft pairs in 450 fb⁻¹, or 300 photons per level at an e⁺e⁻ machine at 365 GeV. Those counts were what a claim would need, not what the action delivers. Now:

| Projection | Ring needed | Charged quantum that must come with it, sampled | proved, with E_U ≥ 4m | Verdict |
|---|---|---|---|---|
| 300 photons per level, e⁺e⁻ 365 GeV, n = 6 to 10 | below 182 GeV | below 5 to 9 GeV | below 9 to 15 GeV | **withdrawn**: excluded for charge 1 by LEP |
| same, n = 1 | below 182 GeV | below 52 GeV | below 91 GeV | **withdrawn**: excluded for charge 1 by LEP ([OPAL](https://arxiv.org/abs/hep-ex/0305031)) |
| 72 soft pairs, LHC, n ≥ 4 | below 6.8 TeV | below 0.49 TeV | below 0.85 TeV | **withdrawn** on the sampled ratio; by proof alone 0.5 to 0.85 TeV stays open |
| level energies of a few GeV | | | | **withdrawn**: with m > 0.5 TeV the lightest rings have levels of 16 to 760 GeV |

The pair rate behind each of them does not follow from the action in any case.

The old statistics are correct as statistics. What fails is the assumption that rings light enough could exist.

## 4.4 Scales the action allows

Lightest rings in the scan, thin-ring order (tens of percent at n = 4), m = 0.51 TeV:

| Coupling | n | M | E(2⁺) | E(2⁻) | E(3⁻) | E(3⁺) | lifetime of 2⁺, of 2⁻ |
|---|---|---|---|---|---|---|---|
| E_U = 4.8 m (s = 1, m₂ = 0.1, g = 6.9) | 4 | 13.5 TeV | 244 GeV | 312 GeV | 678 GeV | 757 GeV | 1.8 × 10⁻²⁰ s, 3 × 10⁻²³ s |
| | 6 | 20.2 TeV | 112 GeV | 142 GeV | 306 GeV | 341 GeV | 2.5 × 10⁻¹⁹ s, 2 × 10⁻²² s |
| | 10 | 33.6 TeV | 44 GeV | 55 GeV | 115 GeV | 128 GeV | 5 × 10⁻¹⁸ s, 2 × 10⁻²¹ s |
| E_U = 1.5 m (s = 1.8, m₂ = 0.9, g = 6.3), σ rate not calculable | 4 | 7.2 TeV | 86 GeV | 110 GeV | 239 GeV | 267 GeV | 1.5 × 10⁻²⁰ s, 4 × 10⁻²³ s |
| | 6 | 10.9 TeV | 40 GeV | 51 GeV | 108 GeV | 121 GeV | 2 × 10⁻¹⁹ s, 2 × 10⁻²² s |
| | 10 | 18.1 TeV | 16 GeV | 20 GeV | 42 GeV | 46 GeV | 3 × 10⁻¹⁸ s, 2 × 10⁻²¹ s |

Everything scales with m. The levels decay promptly by photons and lepton pairs, with no displaced vertex. Exception: in the first row E(3⁻) and E(3⁺) lie above m, so these two can also radiate σ and are broader than the photon width says.

## 4.5 How well can the coupling-free relations identify a ring?

**Correction.** The first version multiplied the chances of two rings and quoted 4.8σ and 5.3σ. That is wrong. A product of p-values is not a p-value, and the search over line assignments was left out. The old output is kept as [identity.json](../../../audit/2026-12-31-production/production/identity.json); the 4.8σ and 5.3σ are withdrawn. The procedure below was fixed in [Amendment 5](PROTOCOL_G_AMENDMENT_5.md).

**Model** (`identification.py`).

- Data: ln E² of the lines, Gaussian. Covariance = photon statistics + energy scale common to all lines + nonlinearity of 0.3% per unit of ln E + finite ring size, whose 1/n² offset is taken as known to 30%.
- Ring: E_j² = U(a_j + b_j x), U > 0, x ≥ 0 free. The common energy scale is absorbed by U and costs nothing.
- Statistic: least χ². "Chance" = how often four unrelated lines fit at least as well as a typical true ring.

| resolution per line | n = 6 | n = 10 | n = 20 |
|---|---|---|---|
| 0.1% | 3 to 6 × 10⁻⁴ | 5 to 15 × 10⁻⁵ | 0.5 to 3 × 10⁻⁵ |
| 0.3% | 4 to 10 × 10⁻⁴ | 1.4 to 4 × 10⁻⁴ | 0.4 to 2 × 10⁻⁴ |
| 1% | 1.2 to 3 × 10⁻³ | 0.8 to 2 × 10⁻³ | 0.8 to 1.7 × 10⁻³ |
| 3% | 0.8 to 1.7 × 10⁻² | 0.8 to 1.6 × 10⁻² | 0.7 to 1.6 × 10⁻² |

Ranges: three ways to draw unrelated lines (log-uniform, uniform, close doublets). The answer moves by a factor of 2 to 6 between them, and nothing in physics selects one.

**Look-elsewhere.** If more than four lines are seen, any four may be tried (n = 10):

| lines seen | 0.3% | 1% |
|---|---|---|
| 4 | 1.4 to 4 × 10⁻⁴ | 0.8 to 2 × 10⁻³ |
| 6 | 2 to 3 × 10⁻³ | 1.1 to 1.3 × 10⁻² |
| 8 | 0.8 to 0.9 × 10⁻² | 5 × 10⁻² |

**Several rings.** Independent p-values combine by Fisher's rule. Two rings (n = 6 and 10) at 1%: 1.4 × 10⁻⁵ before look-elsewhere, not the product 10⁻⁶. To reach 2.9 × 10⁻⁷ each ring must have a chance below 1.2 × 10⁻⁴ (two rings), 1.1 × 10⁻³ (three), 3.4 × 10⁻³ (four), look-elsewhere included.

**So the relations are a consistency test with a power of a few times 10⁻³ per ring. They are not a discovery statistic.** A discovery has to come from the lines themselves, counted over a measured background.

**Photons needed.** A ring made in a collision moves, and that smears its lines far more than the detector does. The mean of ln E, weighted with 1/E, stays unbiased for any speed if emission is symmetric about 90°. Photons per line, background equal to signal, 1.5% detector resolution:

| ring's rapidity | for 3% | for 1% | for 0.3% |
|---|---|---|---|
| 0.1 | 8 | 72 | 800 |
| 0.3 | 70 | 630 | 7000 |
| 0.6 | 310 | 2800 | 31000 |
| 1.0 | 1150 | 10400 | 115000 |

No expected number of rings can be set against this table, because the pair rate does not follow from the action.

## 4.6 What is special to this model

**Against other bound systems.** Misfit of the four lowest lines to the ring relations, as a relative energy error, and the best of all 495 choices of four from twelve lines:

| System | four lowest | best of 495 |
|---|---|---|
| equal spacing, rotor lines | 34% | 1.9% |
| rotor energies | 85% | 7% |
| liquid drop | 33% | 1.8% |
| Coulomb series | 45% | 40% |
| loop held by tension, out-of-plane waves | 25% | 0.8% |
| string, E² linear | 24% | 3.8% |
| membrane | 27% | 2.4% |

If the four lowest lines are seen, 3% resolution rejects every row. If the four lines may be any of twelve, 0.3% is needed.

**What stays degenerate:**

| Prediction | Shared with | Distinguishes this model? |
|---|---|---|
| σ pairs: rate, sin²θ, β³ | every stable charged singlet scalar | no |
| two relations between four levels, four more up to five waves | **every** thin ring without tension that carries a current, whatever makes it; at x = 0 every elastic ring | ring against non-ring: yes. This model against other rings: **no**, exactly degenerate |
| rings only as n with −n | every conserved topological number | no |
| levels ∝ 1/n², Mₙ ∝ n | current rings with fixed pitch | no |
| 1/n² corrections to the relations: r₊n² = −3.2 to −4.0, r₋n² = −1.7 to −2.6 at s = 1, m₂ = 0.1 | depends on s and m₂ | in principle; a 1% to 4% effect at n = 10 |
| Mₙ, Mₙ′, m, E(2⁺), E(2⁻) together | this action: five numbers, four unknowns (s, m₂, g, F) at given turns and charge | **yes** |

**The model-specific test needs both objects**, a ring family and the charged scalar. The sampled link Mₙ ≥ 3.55 n m is weaker than this and is no theorem; proved is only Mₙ > n m/2. To falsify the model with integer charge: find a ring of mass Mₙ and n turns and exclude stable charged scalars up to 2Mₙ/n.
