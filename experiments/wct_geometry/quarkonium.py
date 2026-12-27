"""Density-weighted geometric rest energies of the vector quarkonia (Protocol A, A3).

Radial Schroedinger equation u'' = m_q (V - E) u (reduced mass m_q/2, l = 0, hbar = c = 1, GeV units), solved by shooting on
a matrix grid.  The J_z = +-1 state has the spin-magnetization current |j| ~ |rho'(r)| sin(theta); its lines are circles of
radius r sin(theta), kappa = 1/(r sin theta), tau = 0.  Then <kappa^2>_j = 2 rho(0) / int |rho'| r^2 dr.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh_tridiagonal

from geometry import HBARC

POTENTIALS = {  # Eichten and Quigg, Phys. Rev. D 52, 1726 (1995); V in GeV, r in 1/GeV
    "cornell": (lambda r: -0.52 / r + r / 2.34**2, 1.84, 5.18),
    "martin": (lambda r: -8.064 + 6.898 * r**0.1, 1.8, 5.174),
    "logarithmic": (lambda r: -0.6635 + 0.733 * np.log(r), 1.5, 4.906),
}
STATES = (("J/psi", "c", 0), ("psi(2S)", "c", 1), ("Upsilon(1S)", "b", 0), ("Upsilon(2S)", "b", 1), ("Upsilon(3S)", "b", 2))
PDG = {"J/psi": 3.096900, "psi(2S)": 3.686097, "Upsilon(1S)": 9.46040, "Upsilon(2S)": 10.02340, "Upsilon(3S)": 10.3551}


def radial(V, mass, levels, h=0.002, rmax=36.0):
    r = h * np.arange(1, int(rmax / h))
    E, u = eigh_tridiagonal(2 / h**2 / mass + V(r), np.full(len(r) - 1, -1 / h**2 / mass), select="i", select_range=(0, levels - 1))
    return r, E, u / np.sqrt(h)


def geometry_of(r, u):
    """rho = u^2/(4 pi r^2) and its curvature averages (GeV^2), radii in 1/GeV"""
    h = r[1] - r[0]
    R = u / r
    R0 = (4 * R[0] - R[1]) / 3 if abs(R[0]) else 0.0  # R(r) = R0 (1 + c r + ...): replaced below by a cubic extrapolation
    R0 = np.polyval(np.polyfit(r[:12], R[:12], 3), 0.0)
    rho, rho0 = R**2 / (4 * np.pi), R0**2 / (4 * np.pi)
    drho = np.gradient(np.r_[rho0, rho], h)[1:]
    current = np.sum(np.abs(drho) * r**2) * h
    total_variation = np.sum(np.abs(drho)) * h + abs(rho[0] - rho0) / 2
    return dict(R0_squared=float(R0**2),
                kappa2_current=float(2 * total_variation / current),  # int |rho'| dr * pi / (pi/2 int |rho'| r^2 dr)
                kappa2_density=float(np.sum(u**2 / r) * h) ** 2,
                rms_fm=float(np.sqrt(np.sum(u**2 * r**2) * h) * HBARC))


def rest_energies(potential="cornell", weight=2 / 3, h=0.002):
    V, mc, mb = POTENTIALS[potential]
    waves = {"c": radial(V, mc, 2, h), "b": radial(V, mb, 3, h)}
    out = {}
    for name, flavour, i in STATES:
        r, E, u = waves[flavour]
        g = geometry_of(r, u[:, i])
        g["E0_current"] = float(np.sqrt(weight * g["kappa2_current"]))
        g["E0_density"] = float(np.sqrt(weight * g["kappa2_density"]))
        g["schroedinger_mass"] = float(2 * {"c": mc, "b": mb}[flavour] + E[i])
        g["pdg"] = PDG[name]
        out[name] = g
    return out
