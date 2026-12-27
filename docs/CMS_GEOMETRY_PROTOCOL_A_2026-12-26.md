# Protocol A: physical assignments for the geometric prediction (frozen before any eigenvalue was computed)

Date: 2026-12-26. This file fixes which states, curves, modes, polarizations, observable map and winding rule are used
to test `H_gamma = -d^2/ds^2 + (2/3)(kappa^2 + tau^2)` on the CMS dimuon spectrum. It is committed **before** the
implementation exists. Statistical rules for unopened data are frozen separately (Protocol B).

**What this freeze can and cannot claim.** The target, k0 = 7.025825825825827, is known. So are the masses of the
quarkonia. The person writing this also knows that inverse sizes of J/psi and Upsilon(1S) differ by a factor of roughly
two, which puts the primary quarkonium frequency somewhere near 5 to 10. The geometric part is therefore *retrospective*:
the freeze prevents choosing among assignments after seeing their numbers; it does not make the calculation blind.

## A1. Observable map

`E0 = hbar c sqrt(lambda)`, and the measured quantity is `m = E0/c^2`. Hence `ln m = const + (1/2) ln lambda`: **beta = 1/2**
in the coordinate ln(m/GeV), and `k_n = 4 pi n/|ln(lambda_2/lambda_1)|`. In ln(q^2), beta = 1. Beta is not adjustable.

## A2. Which dimuon states have a curve?

| Class | Physics | Closed curve? | Assignment |
|---|---|---|---|
| S1 continuum | q qbar -> gamma*/Z -> mu mu; semileptonic heavy-flavour pairs | none: pair mass is a continuous kinematic variable of unbound partons, the virtual boson is pointlike | no discrete H_gamma spectrum, hence **no recurrence from the operator** (amplitude 0) |
| S2 quarkonia | J/psi, psi(2S), Upsilon(1S,2S,3S): bound, J^PC = 1^--, S-wave spin triplet | lines of the spin-magnetization current of the constituents, circles kappa = 1/rho, tau = 0 | computed from Schroedinger wave functions, see A3 |
| S3 one generic loop | no identified physical carrier | circle | scale free; only its dimensionless spectrum is tested |

rho, omega and phi lie below 2 GeV and are relativistic; the Z is elementary. Neither gets a curve.

## A3. Primary geometric prediction (S2)

* Constituent radial density from V(r) = -0.52/r + r/(2.34 GeV^-1)^2, m_c = 1.84 GeV, m_b = 5.18 GeV (Cornell; Eichten and
  Quigg 1995). No parameter is changed. Sensitivities: the Martin power law and the logarithmic potential of the same paper.
* The curve weight is the magnitude of the spin-magnetization current, |grad rho x s| (Gordon decomposition), for J_z = +-1.
* Mode: the S wave has no phase along the circle, so R' = 0. Weight of the curvature: 2/3 (spin 1, equal polarization weights).
* `lambda = (2/3) <kappa^2 + tau^2>`, `E0 = hbar c sqrt(lambda)`.
* **Primary pair: J/psi and Upsilon(1S)**, the two ground states. **Winding n = 1**, the first return, because a pattern that
  repeats from one state to the next has one turn between them. No other n is tried for the pass/fail decision.
* Collective version: all five states, weights |psi(0)|^2/E0^2 from the same wave functions, frequency = highest maximum of
  |sum_j w_j exp(i k ln E0_j)| for 3.1 <= k <= 30.
* Alternative weight, reported, not decisive: charge density weight with kappa = 1/r.

## A4. Secondary prediction (S3)

Circle, lambda_m = (m^2 + w) (2 pi/L)^2 with periodic modes. Polarization weights: unpolarized w = 2/3 (primary); transverse to
the tangent w = 1/2 (kappa^2/2 + tau^2), the polarization of a boson from massless quark annihilation; longitudinal w = 1.
Lowest two levels, n = 1; and the collective spectrum of all modes in a mass range of the length of the CMS range.

## A5. Decision rules

| | Requirement for "predicted" |
|---|---|
| G1 frequency | |ln(k_geo/k0)| <= 0.05 (the frequencies fitted freely to H2, G1, G2 scatter by this much) |
| G2 absolute energies | E0 within 10% of the measured masses of all five states (the rest-energy claim itself) |
| G3 ratios | the predicted ln(E0 Upsilon/E0 J/psi) within 5% of the measured logarithmic mass ratio |
| G4 phase | predicted phase k0 ln E0 within pi/4 of the frozen phase |
| G5 sqrt(6) | lambda_2/lambda_1 = 6 follows exactly from an assigned pair of modes, not from a nearest number |
| G6 shape | see Protocol B: the geometric template improves held-out prediction over conventional backgrounds |

G1 alone is **not** a success: a chance hit within 5% has a probability of about 4% per assignment in ln k over 3.1 to 30, and
several assignments are listed. "Independently predicted" requires G1, G2, G3 and G6 together. Every row is reported.
