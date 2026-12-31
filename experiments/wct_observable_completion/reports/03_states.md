# 3. Spherical and other states

Code: `spherical_states.py`, `kinetic_metrics.py`; loops: Protocol E (`experiments/wct_spectrum/loop_geometry.py`).

## 3.1 Bare balls (WCT functional, assumed second-order law)

Norm 400 to 800, A = 4, b = 0.1.

| Question | Result |
|---|---|
| Stable range | second variation non-negative at norm 400, 600, 800 up to l = 3 |
| Discrete or tunable | tunable: size and every frequency change continuously with the norm |
| Dependence on the kinetic metric | lowest amplitude/phase frequency ratio: 1.006 → 1.075, 0.890 → 0.977, 0.356 → 0.395 for d = 0 → 1 |
| Nonlinear stability | kicks of 2% and 10%, time 300: state stays bound, centre moves by at most 4% and 10%, energy drift below 1e-4 of the energy added |
| Spin and parity | J = l, parity (−1)^l, by symmetry |
| Relativistic behaviour | isotropic, but κ differs from ball to ball (report 1, section 1.3): no common speed of light |
| Coupling to light | l = 0: none with one photon; l ≥ 1 phase modes have electric multipoles |
| Formation | not derived; needs a dense medium of the wave |

**No ratio survives a change of metric.** A frequency that can be tuned through a known value is not a prediction. Verdict: UNDERDETERMINED as particles, OBSTRUCTED in a relativistic vacuum.

## 3.2 Other closed shapes

At zero tension and fixed length the energy of a thin line is (B/2)∮κ²ds. Total curvature is at least 2π, so ∮κ² ≥ 4π²/L with equality only for one circle: **every other plane or space curve, solenoid or multiple turn costs more and can relax to the circle** unless twist or contact holds it. Protocol E found negative modes for two- and three-turn circles and the figure eight.
Lines whose cross-section winds as well carry twist; a circle with twist is stable up to a critical twist (Michell), beyond which it buckles out of the plane. The healthy theory has such lines, but their constants were not computed. Verdict for toroidal states with twist: UNDERDETERMINED, not examined further.

## 3.3 Relativistic droplets

A charged droplet of |ψ_t|² − |∇ψ|² − (ρ − ρ² + 0.3ρ³) has inertia equal to energy (1e-10). Its surface modes follow the drop law with relativistic inertia

ω_l² = l(l − 1)(l + 2)(M − Q dM/dQ)/(M R²).

| R | 5.4 | 40.8 |
|---|---|---|
| ω₂ field / law | 0.922 | 0.966 |
| ω₃/ω₂ | 1.800 | 1.896 |

The large-drop value √(30/8) = 1.936 needs no coefficient. It is generic to every liquid drop and is reached slowly. Verdict: MATHEMATICALLY_DERIVED_ONLY: no assignment, no production and a size-dependent correction.
