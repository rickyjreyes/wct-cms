# Protocol F, amendment 1: finite-ring correction of the level ratios

Dated 2026-12-31, after the freeze (commit 022df00) and after tests F1 and F2. No observed number enters: F1 and F2 say nothing about level ratios.
The frozen files stay as they are. This file replaces section 1's error column and section 3, item 5, for all later tests.

## Why

The frozen errors (0.5%, 1.5%, 1.5% for 10 turns or more) came from rings in a control model. The healthy theory was then solved directly (`healthy_modes.py`: linearised field equations on the relaxed ring, no thin-line step).
At 10 turns its three-wave ratios lie 2.0% to 3.2% below the thin-ring values. **The frozen errors were too small.**

## Amended prediction

ln(E_j/E(2⁺)) = ln(thin ring) + C_j/n²

| ratio | thin ring | C_j | at n = 10 |
|---|---|---|---|
| E(2⁻)/E(2⁺) | √(5/3) = 1.2910 | −0.45 ± 0.2 | 1.285 ± 0.003 |
| E(3⁻)/E(2⁺) | 2√2 = 2.8284 | −2.4 ± 0.5 | 2.761 ± 0.014 |
| E(3⁺)/E(2⁺) | √10 = 3.1623 | −3.0 ± 0.5 | 3.069 ± 0.015 |

The C_j come from three coupling choices at n = 6 and 10 and one at n = 14; the errors are the spread. n is common to the three ratios, so the correction adds one unknown, not three.
Quantum corrections are of order b/E(2⁺), b the rotational constant. When b/E(2⁺) exceeds 0.001, add 3b/E(2⁺) to every error.

## Amended rule for a ring claim

1. Use `finite_size.relation` with the measured ratio errors, n ≥ 10 unknown unless measured. Claim at p < 2.9e-7.
2. With perfect data one ring reaches 4.9 sigma (frozen version: 4.3). A 5 sigma claim therefore needs two rings of different winding number, each with all three excited levels established; their probabilities are multiplied, then multiplied by the number of pairs of rings tried.
3. A ring with fewer than 10 turns is outside the claim.
