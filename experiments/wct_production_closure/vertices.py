"""Vertices, tree amplitudes and channels that follow from the relativistic ring action, with the photon coupled to the exact phase symmetry of sigma.

Action (mostly-plus metric, n = (phi, sigma) on the unit three-sphere, F the only mass scale, g the gauge coupling of phi, c = s/g^2 the Skyrme coefficient):
  L = -F^2 [ |D phi|^2 + |D sigma|^2 + m^2 |sigma|^2 ] - G^2/(4 g^2) - (c/2) [ (d_mu n.d^mu n)^2 - (d_mu n.d_nu n)^2 ] - f^2/4
  D phi = (d - i V) phi,  D sigma = (d - i q e a) sigma,  m = sqrt(m2) g F,  m_V = sqrt(2) g F.
Particles: sigma, sigma* (charge +-q e, mass m), V (neutral vector), photon. Nothing else is light; rings are the solitons with degree n.
"""
import json
import sys

import numpy as np
import sympy as sy
from scipy.optimize import brentq


def vertices():
    """Unitary gauge phi = sqrt(1 - |sigma|^2): the potential vertices up to four fields, read off by expansion. h counts fields."""
    h, a, b = sy.symbols("h a b", real=True)                           # sigma = h (a + i b)/sqrt2 /F ...
    da, db, V, A, q, e, F, m, g = sy.symbols("da db V A q e F m g", real=True)
    r2 = h ** 2 * (a ** 2 + b ** 2)
    dphi = -h ** 2 * (a * da + b * db) / sy.sqrt(1 - r2)
    kin = dphi ** 2 + (1 - r2) * h ** 2 * V ** 2 + h ** 2 * ((da + h * q * e * A * b) ** 2 + (db - h * q * e * A * a) ** 2) + m ** 2 * r2
    ser = sy.expand(sy.series(kin, h, 0, 5).removeO())
    return {k: sy.factor(ser.coeff(h, k)) for k in (2, 3, 4)}


def waves():
    """Tree partial waves of the four matter fields at energies far above the masses: the O(4) model with f^2 = 2 F^2 plus the Skyrme term.
    By the equivalence theorem the fourth field is the longitudinal V. A(s,t,u) multiplies delta_ab delta_cd."""
    s, t, z, f, c = sy.symbols("s t z f c", positive=True)
    A = lambda x, y, w: x / f ** 2 - c / (2 * f ** 4) * (2 * x ** 2 - y ** 2 - w ** 2)
    tt, uu = -s * (1 - z) / 2, -s * (1 + z) / 2
    T = {0: 3 * A(s, tt, uu) + A(tt, s, uu) + A(uu, tt, s), 1: A(tt, s, uu) - A(uu, tt, s), 2: A(tt, s, uu) + A(uu, tt, s)}
    P = {0: 1, 1: z, 2: (3 * z ** 2 - 1) / 2}
    return {(I, J): sy.factor(sy.integrate(sy.expand(T[I] * P[J]), (z, -1, 1)) / (64 * sy.pi)) for I, J in ((0, 0), (0, 2), (1, 1), (2, 0), (2, 2))}


def reach(c, _w=[None]):
    """Lowest energy, in units of F, at which a tree partial wave reaches 1/2 in size."""
    if _w[0] is None:
        s, f, cc = sy.symbols("s f c", positive=True)
        _w[0] = [sy.lambdify((s, cc), v.subs(f, sy.sqrt(2)), "math") for v in waves().values()]
    es = np.geomspace(.05, 60, 4000)
    best = np.inf
    for w in _w[0]:
        y = np.abs([w(x * x, c) for x in es])
        i = np.argmax(y >= .5)
        if y[i] >= .5:
            best = min(best, brentq(lambda x: abs(w(x * x, c)) - .5, es[i - 1], es[i]))
    return float(best)


def pair_cross_sections():
    """Unpolarised, one photon or two photons, point scalar of charge q; beta its speed. Derived from the vertices q e (k1 - k2) and 2 q^2 e^2 g."""
    al, q, s, be, z, Q = sy.symbols("alpha q s beta z Q", positive=True)
    # fermion pair -> photon -> scalar pair: sum |M|^2/4 = (e^4 q^2 Q^2/s^2) (1/4) Tr[p2 K p1 K], K = k1 - k2, K.p1 = -K.p2 = -s beta z/2, K^2 = -s beta^2
    trace = 4 * (2 * (-s * be * z / 2) * (s * be * z / 2) - (s / 2) * (-s * be ** 2))
    M2 = (4 * sy.pi * al) ** 2 * q ** 2 * Q ** 2 / s ** 2 * trace / 4
    ee = sy.simplify(sy.integrate(M2 * be / (32 * sy.pi * s), (z, -1, 1)))
    # two photons: helicity amplitudes M(++) = 2 e^2 q^2 (1 - be^2)/(1 - be^2 z^2), M(+-) = 2 e^2 q^2 be^2 (1 - z^2)/(1 - be^2 z^2)
    e2 = 4 * sy.pi * al * q ** 2
    den = 1 - be ** 2 * z ** 2
    M2 = (2 * e2) ** 2 * ((1 - be ** 2) ** 2 + be ** 4 * (1 - z ** 2) ** 2) / den ** 2 / 2
    gg = sy.integrate(sy.apart(M2, z), z)
    gg = (gg.subs(z, 1) - gg.subs(z, -1)) * be / (32 * sy.pi * s)
    L = sy.log((1 + be) / (1 - be))
    neat = 2 * sy.pi * al ** 2 * q ** 4 / s * (be * (2 - be ** 2) - (1 - be ** 4) * L / 2)
    assert abs(complex(sy.N((gg / neat).subs({al: .1, q: 1, s: 3, be: sy.Rational(3, 5)}))) - 1) < 1e-9
    return dict(ee=ee, gg=neat), (al, q, s, be, Q)


def gauge_check():
    """Compton amplitude of the vertices: k1.eps terms cancel when a polarisation is replaced by its momentum (scalar electrodynamics with the contact vertex)."""
    p1p2, p1k1, p1k2, p2k1, p2k2, e1e2, k1e2, p1e2, p2e2, k1k2, m = sy.symbols("p1p2 p1k1 p1k2 p2k1 p2k2 e1e2 k1e2 p1e2 p2e2 k1k2 m")
    # gamma(k1) gamma(k2) -> S(p1) S*(p2), all products in mostly-minus; M = 4 (p1.e1)(p2.e2)/(2 p1.k1) + 4 (p1.e2)(p2.e1)/(2 p1.k2) - 2 e1.e2 ... up to sign
    M = lambda p1e1, p2e1, ee: -4 * p1e1 * p2e2 / (2 * p1k1) - 4 * p1e2 * p2e1 / (2 * p1k2) + 2 * ee
    x = M(p1k1, p2k1, k1e2)
    # momentum conservation: k1 + k2 = p1 + p2, e2.k2 = 0 -> k1.e2 = p1.e2 + p2.e2; on shell p2.k1 = p1.k2
    return sy.simplify(x.subs({k1e2: p1e2 + p2e2, p2k1: p1k2}))


SELECTION = [
    ["degree n", "homotopy class of (phi, sigma): R^3 -> S^3, exact for smooth fields on the sphere", "rings only in pairs n, -n (or sets with total 0); threshold 2 M_n"],
    ["charge q", "phase of sigma", "sigma only in pairs; threshold 2 m; sigma is stable"],
    ["C_phi", "phi -> phi*, V -> -V", "no single V, no photon-V mixing at any order"],
    ["C = C_phi C_sigma", "keeps n; photon and V odd", "one photon -> ring pair needs C odd: J = 0^{++} with 1^{+-}, 1^{+-} with 2^{++}, ...; two J = 0 ground states need two photons"],
    ["parity and spin", "one photon is 1^{--}", "ring pair in odd relative L; amplitude at threshold ~ velocity, rate ~ velocity^3"],
]


def main(out):
    v, w = vertices(), waves()
    x, sy_ = pair_cross_sections()
    r = dict(vertices={k: str(e) for k, e in v.items()}, waves={f"I{a}J{b}": str(e) for (a, b), e in w.items()}, gauge=str(gauge_check()),
             cross_sections={k: str(e) for k, e in x.items()}, reach={str(c): reach(c) for c in (0., .01, .03, .1, .3, 1., 3., 10.)}, selection=SELECTION)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1])
    for k, e in r.items():
        print(k, e if not isinstance(e, dict) else "")
        if isinstance(e, dict):
            for a, b in e.items():
                print("   ", a, b)
