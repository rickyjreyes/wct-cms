# Geometric origin of the CMS scale candidate

26 December 2026. [Derivation](CMS_SPECTRUM_DERIVATION_2026-12-26.md), [Protocol E](CMS_SPECTRUM_PROTOCOL_E_2026-12-26.md) (frozen in `95ecb37`), [LaTeX section](CMS_SPECTRUM_SECTION_2026-12-26.tex). No CMS event file was opened, no residual was recomputed, and all earlier verdicts stand.

## Answer

- **The geometric derivation of √6 is complete under one stated premise.** For a neutral wound ring with a wave-type time law, ω₃/ω₂ → √6 follows from symmetry, and every first correction is fixed by the straight tube.
- **One justified observable map exists.** It is not decay but a *transition*: the bent ring returns to rest and emits a muon pair. The pair mass ends at ħω, so the ratio of the first two end points tends to √6 and k → 7.0134.
- **That map does not explain the CMS feature.** It fails all four rules fixed beforehand. The recorded wave also appears in same-sign pairs, where a photon cannot act, and is at least 15 times larger than the map allows.
- **√6 is not specific to WCT.** Any local, tension-free ring with ordinary inertia has it.

## 1. Completed mathematics

| Result | Status |
|---|---|
| Full operator for both displacements, phase and density, with current | derived; matches the full second variation |
| ω₂ and ω₃ in a full 3D nonlinear evolution | 0.02387 and 0.05202, against 0.02386 and 0.05220 |
| Finite winding: ω₃/ω₂ = √6(1 + 5α/2R²), α from the straight tube | confirmed in nine rings, within 0.6% at 40 turns |
| Shortfalls of successive ratios stand as 7 : 5, with no coefficient | approached: 1.39 at 40 turns |
| Circle as the only stable thin loop | proved for planar loops with two or more turns of the tangent; numerical for the figure eight; literature for the rest |
| Correct shape operator −∂² − (3/2)κ² + Λ, acting on the slope | derived; replaces H_γ for the shape |
| Magnetic self-field, closed formula | derived; lowers the ratio towards 1.766 |
| Rest energy E₀ = 2πn × current | derived; within 1.0 to 4.3% at 40 turns |
| Isotropic inertia, needed for a relativistic mass, forces 2√2 for the in-plane modes | derived; the computed rings do not satisfy it |
| Ladder of ball states, factor e^(−2θ), cosh θ = m₀√(1+A) | derived and confirmed; a ladder in spin and distance from a threshold |

![Finite rings and time evolution](../audit/2026-12-26-spectrum/figures/fig1_ring_law.png)

## 2. When √6 survives

It survives a change of couplings, of extra local inertia, and of winding once the ring is large. It fails with a net current (3/2 to 4, only the product of the two branches keeps √6), with a strong self-field, for in-plane modes, and for multiply covered or figure-eight loops, which are unstable.

Finite winding and self-field both *lower* the ratio, so a neutral ring gives k slightly above 7.0134. The recorded 7.0258 lies on that side. It would need 143, 150 or 223 turns in the three examples, or a self-field of χ = 0.012. Nothing in the theory fixes either, so this is a fit with a free number, not a
prediction.

## 3. Unsuccessful physical mapping

| Rule | Prediction of the map | Recorded | Result |
|---|---|---|---|
| E1 frequency, with turns fixed independently | 7.0134 in the limit; the number of turns is not fixed | 7.0258 | **fails** |
| E2 charge | no wave in same-sign pairs | 9.9 ± 0.7% | **fails**, 14σ |
| E3 size | at most 0.74%, even if every pair came from it | 11.4% | **fails** |
| E4 regularity | spacings in ln m of 0.90, 0.60, 0.46, 0.37 | one spacing, 0.89, over 4.6 periods | **fails** |

About the 0.18% agreement: among the 13 derived families, the chance that one lies this close to a given number is 3%. This is not evidence, because √6 was already known as the match when this work began.

![Edges](../audit/2026-12-26-spectrum/figures/fig3_edges.png)

**Other maps**

| Map | Why it fails |
|---|---|
| Mass = E₀ + ħω for modes 2 and 3 | spin 2 and 3 cannot decay through one photon |
| Ladder of ball states as mass recurrence | wrong variable, one spin per step. Its frequency runs continuously from 6.0 to 8.0 with m₀, so it passes through 7.03 without meaning |
| Ball mode ratios | continuous in the norm, no fixed value |
| Mode pair 1⁻ states | allowed, but masses contain the unknown E₀ |

A weak effect is not excluded: edges of the predicted size are far below the 5.5% that Protocol C leaves open. The recorded feature itself is explained by muon thresholds and kinematics (Protocols C and D).

## 4. Independent predictions

Usable for any system in which such a ring is proposed, and free of the CMS number:

1. Transition end points at 1 : 2.449 : 4.472 : 7.071 for a large neutral ring.
2. Their shortfalls at finite size stand as 5 : 7 : 9.
3. Photon order M_p for out-of-plane and E_p for in-plane modes.
4. Γ(M3)/Γ(M2) = (72/7)(ω₂R/c)². (Derived after the freeze; not compared with anything.)
5. In-plane partners at √(3/5) and √(4/5) of the out-of-plane frequencies if the ring is relativistic.
6. Opposite-sign pairs only, with smooth end points.

## 5. What is missing

1. **A relativistic medium whose static energy is F.** Test: it must make the inertia of the ring isotropic. The computed rings give 2.6 to 4.2 instead of 1.
2. **A rule that selects the number of turns.**
3. **Physical values** of the couplings, m₀, ħ and e in field units.
4. **A coupling to quarks.** Without it no yield can be predicted.

Until 1 to 3 exist, no frequency in GeV follows, and a new search in the reserved CMS files would test nothing.

## 6. Limits

- The time law and the minimal coupling to the photon are assumed.
- Ring formulas are expansions for large rings, without error bounds. The in-plane series needs R well above 33 length units and is not usable at A = 1 for the sizes computed.
- The 3D evolution covers one ring for about two periods.
- Self-field and photon coupling are thin-ring results at first order.
- The spin rule uses semiclassical quantization.
- The size limit of 0.74% refers to the plateau of a transition spectrum over 2 to 120 GeV; it is an estimate, not a detector simulation.
- Ball states were studied at one pair of couplings.

## 7. Reproduce

```bash
pip install -e .[dev] && cd experiments/wct_spectrum
```

| Command | Time |
|---|---|
| `python tube_series.py a` (also b, c) | 1 min each |
| `python current_check.py 2` (also 3) | 40 s each |
| `python evolve.py 0.3 1.0` (also `1.5 1.0`) | 2 min each |
| `python ladder.py`, `loop_geometry.py`, `ring_law.py`, `transitions.py`, `compare.py`, `identities.py`, `spectrum_figures.py` | seconds each |
| `pytest -q ../../tests/test_wct_spectrum.py` | 30 s |
