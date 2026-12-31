# Protocol F, amendment 2: the ring's own magnetic field

Dated 2026-12-31, after amendment 1. No observed number enters. The frozen files and amendment 1 stay as they are.

## Why

The photon transitions need the wave to carry charge. The same charge gives the ring a current and a magnetic field, and I had not put that field into the level energies.
It is small against the mass (about 1%), but **not small against the bending energy** that sets the levels. The frozen ratios hold only when the number x below is under 0.01.

## Amended prediction

x = I²R²/(4πB) = α M² R/(4π n² E_b). In units of B/(U R⁴):

| level | (energy)² | x = 0 | x = 1 | x = 10 |
|---|---|---|---|---|
| 2⁺ | (4/5)(9 + 7x) | 1 | 1 | 1 |
| 2⁻ | 12 + (20/3)x | 1.291 | 1.208 | 1.116 |
| 3⁻ | (9/10)(64 + (64/3)x) | 2.828 | 2.449 | 1.987 |
| 3⁺ | 72 + (104/5)x | 3.162 | 2.693 | 2.105 |

(last three columns: energy over that of 2⁺). The C/n² of amendment 1 applies on top.

- In the healthy theory x = (0.16 to 1.6) n²/e_s², e_s the strong gauge coupling, for wave quanta of unit charge. A semiclassical ring needs e_s² below about 10 n, so **x is at least about 0.2 at 10 turns**. If the quanta carry a fraction ε of the unit charge, multiply by ε².
- x is not a free parameter once masses are known: with b the rotational constant, R = (Mb)^{-1/2}, and D = M[n+1] + M[n−1] − 2M[n], the bending energy is E_b = n²D/2 + αM²R/(4πn²). This replaces registry entry F-9.
- Extra error on each log ratio: y = αMR/(2πn²), the share of the field in the inertia, not computed.
- The value √6 of E(3⁻)/E(2⁺) at x = 1 is an accident of this curve. It has nothing to do with the historical map and may not be used in its support.

## Amended rule for a ring claim

1. Statistic: `self_field.relation`, with x free unless masses fix it. Claim at p < 2.9e-7.
2. One ring with x free reaches only 3.2 sigma, because the uncomputed error y grows with x. With x known to 5% from masses it reaches 4.5 to 4.7 sigma (300 to 3000 photons per level). A 5 sigma claim needs two rings, the second tested with x fixed by the first or by masses; the probabilities are multiplied, then multiplied by the number of pairs tried.
3. The search for existence (Protocol F, section 3) uses the curve above with x scanned over 0 to 30 in 13 steps; the scan enters the global p-value.
