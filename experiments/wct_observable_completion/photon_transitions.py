"""Photons from a relativistic ring at rest that carries a phase current: rates, their ratio, and branching to the rotational band.

The gauge coupling is the unique leading one, d_a theta -> d_a theta + e A_a on the loop. The ring is neutral and carries a current I.
A vibration moves the current; in the plane it also separates charge, because the pitch stays constant while the length element changes.
One quantum p: z = zeta exp(i p phi), zeta^2 = hbar/(2 M w); radial xi with xi^2 = hbar/(2 M w (1 + 1/p^2)).
Lowest order in k R, magnetic moment mu = pi R^2 I / c:
  out2 (K=2, parity -): M2,       rate = (2/5) mu^2 k^5 zeta^2 / hbar
  in2  (K=2, parity +): E2 + M3,  rate = (1/360 + 4/315) mu^2 k^7 R^2 xi^2 / hbar = (13/840) mu^2 k^7 R^2 xi^2 / hbar
radiate() sums the radiation of the moving loop over directions without any multipole expansion and must reproduce both. With x > 0 the photon has mass
x E and turns into a lepton pair; the longitudinal part of the conserved current then enters with weight x^2.
template() is the resulting pair-mass spectrum per real photon. Its shape is fixed by the loop; only the level energy E is free at small kR.
"""
import json
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sy
from sympy.physics.quantum.cg import CG

M2_OUT = Fr(2, 5)
E2_IN, M3_IN = Fr(1, 360), Fr(4, 315)
M3_OUT = Fr(2, 105)                                                   # three waves, out: rate = (2/105) mu^2 k^7 R^2 zeta^2 / hbar
E3_IN, M4_IN = Fr(5, 13608), Fr(1, 4536)                              # three waves, in: (1/1701) mu^2 k^9 R^4 xi^2 / hbar
ALPHA = 1 / 137.036
LEVELS = (("2+", "in", 2, sy.Rational(36, 5)), ("2-", "out", 2, sy.Integer(12)), ("3-", "in", 3, sy.Rational(288, 5)), ("3+", "out", 3, sy.Integer(72)))


def radiate(kind, kR, p=2, eps=1e-4, nphi=256, nth=48, x=0.):
    """Rate / (mu^2 k^5 a^2 / hbar) for a matrix element of amplitude a = eps R, by differencing the full loop current. R = c = hbar = I = 1."""
    ph = 2 * np.pi * np.arange(nphi) / nphi
    dp = 2 * np.pi / nphi
    nodes, wx = np.polynomial.legendre.leggauss(nth)
    qR = kR * np.sqrt(1 - x * x)                                      # momentum of the photon; kR is its energy
    az = 2 * np.pi * np.arange(16) / 16
    tot = 0.
    e = np.exp(1j * p * ph)
    for c, w in zip(nodes, wx):
        s = np.sqrt(1 - c * c)
        for a in az:
            n = np.array([s * np.cos(a), s * np.sin(a), c])

            def j(z, r, I1):
                X = np.array([r * np.cos(ph), r * np.sin(ph), z])
                dX = np.array([_d(X[0], p), _d(X[1], p), _d(z, p)])
                return ((1 + I1) * dX * np.exp(-1j * qR * (n @ X))).sum(1) * dp
            # first order in the complex amplitude: real and imaginary parts are separate real motions
            out = 0
            for part, f in ((e.real, 1), (e.imag, 1j)):
                if kind == "out":
                    d = (j(eps * part, np.ones(nphi), 0) - j(-eps * part, np.ones(nphi), 0)) / 2
                else:
                    d = (j(0 * ph, 1 + eps * part, 0) - j(0 * ph, 1 - eps * part, 0)) / 2
                out = out + f * d
            if kind == "in":                                          # current that carries the separated charge: d_phi I1 = i w lambda R, lambda = w xi/p
                I1 = kR * (kR * eps / p) / p * e
                X0 = np.array([np.cos(ph), np.sin(ph), 0 * ph])
                dX0 = np.array([-np.sin(ph), np.cos(ph), 0 * ph])
                out = out + (I1 * dX0 * np.exp(-1j * qR * (n @ X0))).sum(1) * dp
            v = np.cross(n, out)
            tot += w * 2 * np.pi / 16 * float((abs(v) ** 2).sum() + x * x * abs(n @ out) ** 2)
    rate = qR / (2 * np.pi) * tot
    return rate / (np.pi ** 2 * kR ** 5 * eps ** 2)


def _d(f, p):
    k = np.fft.fftfreq(len(f), 1 / len(f))
    return np.fft.ifft(1j * k * np.fft.fft(f)).real


def share(kind, p=2, kR=.02, xs=np.linspace(0, .98, 12)):
    """Rate into a photon of mass x E over the rate into a real one, as c (1 - x^2)^(p + 1/2) + (1 - c)(...): returned as numbers to be interpolated."""
    r = np.array([radiate(kind, kR, p=p, x=float(x)) for x in xs])
    return xs, r / r[0]


def shape(kind, p, x):
    """Rate into a photon of mass x E over the rate into a real one, lowest order in kR. y = 1 - x^2.
    Out: y^(p + 1/2). In: the electric part has a charge and a current amplitude that nearly cancel at x = 0, plus a longitudinal part."""
    y = 1 - np.asarray(x, float) ** 2
    if kind == "out":
        return y ** (p + .5)
    e, m = (E2_IN, M3_IN) if p == 2 else (E3_IN, M4_IN)
    a, b = float(e / (e + m)), p * p / (p + 1)
    return a * y ** (p - .5) * ((1 - b * y) ** 2 + p / (p + 1) * (1 - y)) / (1 - b) ** 2 + (1 - a) * y ** (p + 1.5)


def pair_spectrum(kind, p, m, E, mu):
    """Lepton pairs per real photon and per unit ln m."""
    m = np.asarray(m, float)
    x = np.clip(m / E, 0, 1)
    return np.where((m > 2 * mu) & (m < E), 2 * ALPHA / (3 * np.pi) * shape(kind, p, x) * pair_factor(np.maximum(m, 1e-12), mu), 0.)


def rates(z, M_over_E):
    """Photon rates of the four lowest levels relative to the first, for z = E(2+) R / hbar c. M/E(2+) enters only the common zero-point factor."""
    out = {}
    for name, kind, p, s2 in LEVELS:
        e = float(sy.sqrt(s2 / LEVELS[0][3]))
        k, q2 = e * z, 1 / (2 * M_over_E * e)                         # photon momentum x R; (zero-point amplitude)^2
        if kind == "out":
            out[name] = float({2: M2_OUT, 3: M3_OUT}[p]) * k ** (2 * p + 1) * q2
        else:
            out[name] = float({2: E2_IN + M3_IN, 3: E3_IN + M4_IN}[p]) * k ** (2 * p + 3) * q2 / (1 + 1 / p ** 2)
    return out


def pair_factor(m, mu):
    """beta (1 + 2 mu^2/m^2): the lepton threshold."""
    y = np.clip(1 - 4 * mu * mu / m ** 2, 0, None)
    return np.sqrt(y) * (1 + 2 * mu * mu / m ** 2)


def width_ratio():
    """Rate(2+)/Rate(2-) = c (E R / hbar c)^2 with E the 2+ energy: frequencies in the ratio sqrt(3/5), zero-point factor 1/(1 + 1/4)."""
    c = (E2_IN + M3_IN) / M2_OUT * Fr(4, 5) * Fr(9, 25)
    return c


def band(l, K=2, C=-1):
    """Shares of a multipole-l photon from the level (J = |K|, C) to the K = 0 band J' (C' = (-1)^J'), before phase space."""
    out = {}
    for J in range(0, 2 * abs(K) + l + 1):
        if (-1) ** J * -1 != C or J > l + abs(K) or J < abs(l - abs(K)):
            continue
        cg = CG(sy.Integer(abs(K)), sy.Integer(abs(K)), sy.Integer(l), sy.Integer(-abs(K)), sy.Integer(J), sy.Integer(0)).doit()
        out[J] = sy.nsimplify(2 * cg ** 2)
    return out


def pairs(kind, p, r, n=20000):
    """Lepton pairs per photon for a level spacing r x (2 m_lepton)."""
    m = np.geomspace(1, r, n)
    return float(np.trapezoid(pair_spectrum(kind, p, m, r, .5), np.log(m)))


def main(out):
    xs = np.array([0, .2, .4, .6, .8, .9])
    r = dict(rates={}, width_ratio=str(width_ratio()), width_ratio_value=float(width_ratio()),
             band_M2={f"C={c:+d}": {str(k): str(v) for k, v in band(2, 2, c).items()} for c in (-1, 1)},
             band_M3={f"C={c:+d}": {str(k): str(v) for k, v in band(3, 2, c).items()} for c in (-1, 1)}, pairs_per_photon={})
    for name, kind, p, s2 in LEVELS:
        exact = {("out", 2): M2_OUT, ("in", 2): E2_IN + M3_IN, ("out", 3): M3_OUT, ("in", 3): E3_IN + M4_IN}[kind, p]
        n = 2 * p - 4 if kind == "out" else 2 * p - 2
        R = [radiate(kind, k, p=p) / k ** n for k in (.02, .04)]
        _, s = share(kind, p, kR=.02, xs=xs)
        r["rates"][name] = dict(exact=str(exact), exact_value=float(exact), direct=float(R[0] + (R[0] - R[1]) / 3), shape_x=xs.tolist(), shape_direct=s.tolist(), shape_law=shape(kind, p, xs).tolist())
        r["pairs_per_photon"][name] = {str(q): pairs(kind, p, q) for q in (1.5, 2, 5, 20, 100, 1000)}
    with open(out, "w") as f:
        f.write(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
