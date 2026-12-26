# Protocol C, stage 1: geometries beyond the circle (frozen before computing)

Date: 2026-12-26. Committed and pushed before `general.py` was run on any of the systems below. Basis: *Scale–Winding Geometry of
Physical Spectra* (21 pages, SHA-256 `3ba611c9...f00400`), read in full. Nothing here changes a verdict of Protocols A and B.

## What failed and what did not

Protocol A tested one assignment: circular current lines of quarkonium, one loop mode per state, the pair J/psi and Upsilon(1S), mass equal to
the geometric rest energy. That assignment failed G1 to G6. The general statements of the manuscript (the operator H_gamma, the density-weighted
identity, dilation, conditional phase closure) are mathematics and were not tested by it; the manuscript itself leaves loop, polarization, mode
pair and observable map open. This stage asks whether physics *outside* the CMS spectrum fixes those choices, and what then follows.

## Rules

* No geometry, mode, pair, winding number, weight or potential is chosen or changed after seeing its distance from k = 7.025825825825827.
  Every result is reported, with the number of tries.
* n = 1 everywhere: the manuscript allows n = 1 only if no intermediate maximum is missing, hence the **two lowest** levels are the primary pair of
  a level sequence. Other pairs are listed as secondary.

## Calculations (`experiments/wct_geometry/general.py`)

| | Geometry | Independent input |
|---|---|---|
| S | Two loops of equal shape and any size ratio | none (theorem; checked on planar and knotted loops, 4 frame weights, 3 modes) |
| O | Quark orbits with nonconstant curvature: S states quantized by Bohr–Sommerfeld with L = 1/2 (Langer) in the Cornell, Martin and logarithmic potentials of Eichten and Quigg; closed over one radial period, planar | published potentials; frame weights equal, tangent, normal, transverse; both the lowest eigenvalue and the dwell-time (density) average |
| M | Collective modes: rest-energy circle (3 frames), vortex loop under binormal flow, elastic ring, tension loop, rotating string, rigid rotor, drop, bubble, quark and gluon modes of a spherical bag | textbook dispersion relations; lowest four levels |
| R | sqrt(6): exact occurrences, prevalence among all pairs of M, chance that a random target is hit equally well, crossings on ellipses | none |

Disclosure: while the list M was being written it was noticed by hand that the vortex loop, omega ~ n sqrt(n^2 - 1), gives omega_3/omega_2 = sqrt(6)
exactly. The list was not changed because of that. It is therefore a *known* coincidence of this protocol, not a prediction made in ignorance.

## Criteria

* **O supports the recurrence** if one frame weight and one level definition give, in all three potentials and for the same pair, k within 5% of k0,
  **and** the rest energies agree with the measured masses within 10%. Number of pairs tried and number expected by chance are given.
* **M supports the recurrence** if a primary pair is within 1% of k0 **and** the level sequence is geometric (second difference of ln E zero
  within 2%), which Eq. 42 of the manuscript requires for a repeated logarithmic period. One interval alone is a numerical relation.
* Every primary frequency of M and the collective maxima of O (equal frame, eigenvalue) go into the data test of stage 2, whatever they are.
