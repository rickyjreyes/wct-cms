"""Which loops can carry the modes, and what a magnetic self-field does to them.   python loop_geometry.py   (a few seconds)

1. Zero-tension filaments of fixed length are elastica. For a planar one the slope y = w' of an out-of-plane displacement w feels
   M = -d2/ds2 - (3/2) kappa^2 + Lambda  (kappa'' + kappa^3/2 - Lambda kappa = 0),  with  int y ds = 0.
   Rigid tilts give M cos(theta) = M sin(theta) = 0.  A negative eigenvalue on int y = 0 means that the loop turns over.
2. The Neumann energy -(e I)^2/2 * oint oint dl.dl' / 4 pi |r-r'| changes the out-of-plane eigenvalues of a circle by a closed sum.
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipe, ellipj, ellipk

OUT = Path(__file__).resolve().parents[2] / "audit/2026-12-26-spectrum/theory"


def negative(kappa, Lam, L):
    """Eigenvalues of M on periodic functions with zero mean, times (L/2 pi)^2."""
    N = len(kappa)
    k = np.fft.fftfreq(N, 1. / N)
    F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)
    D = (F.conj().T * (2 * np.pi * k / L) ** 2 @ F).real
    M = D + np.diag(Lam - 1.5 * kappa ** 2)
    P = np.eye(N) - 1. / N
    w = np.linalg.eigvalsh(P @ M @ P + 1e6 * np.ones((N, N)) / N)[:-1]
    return w[:6] * (L / 2 / np.pi) ** 2


def circle(m, N=240):
    """Circle covered m times, arc length 2 pi m."""
    return negative(np.ones(N), .5, 2 * np.pi * m)


def figure_eight(m=1, N=240):
    """kappa = 2 k cn(s|k), closed when 2E(k) = K(k)."""
    q = brentq(lambda q: 2 * ellipe(q) - ellipk(q), .5, .99)
    L = 4 * ellipk(q) * m
    s = np.arange(N) * L / N
    return q ** .5, negative(2 * q ** .5 * ellipj(s, q)[1], (2 * q - 1), L)


def odd_sum(p): return sum(Fraction(1, 2 * j - 1) for j in range(1, p + 1))


def field_number(p, N=400000):
    """w_p: out-of-plane stiffness of a circular current loop from its own field. The energy of zeta = eps cos(p phi) changes by
    (e I)^2 eps^2/(8 R) * w_p, with the local (logarithmic) part balanced by the tension that keeps R stationary."""
    d = 1e-4                                                           # angular cut-off; the result does not depend on it
    t = d + (np.pi - d) * (np.linspace(0, 1, N) ** 4)
    s = np.sin(t / 2)
    I = lambda f: 2 * np.trapezoid(f, t)
    dN = (np.pi / 2) * I(p * p * np.cos(p * t) / s - np.cos(t) * (1 - np.cos(p * t)) / (4 * s ** 3) * 1.) + np.pi * p * p
    N0 = lambda dd: np.pi * I(np.cos(t) / s) if dd is None else None
    J = I(np.cos(t) / s)                                               # N0 = pi R J(a/R);  dJ/dln R = 4 cos/..=2*2/d*d = 4
    dN0 = np.pi * (J + 4.)
    # E = T0 length - (eI)^2 N/(8 pi);  2 pi T0 = (eI)^2 dN0/(8 pi)
    return float((dN0 / (2 * np.pi) * np.pi * p * p / 2 - dN) / np.pi)


def main():
    k8, f8 = figure_eight()
    r = dict(circle={m: circle(m).round(9).tolist() for m in (1, 2, 3)}, figure_eight=dict(modulus=k8, levels=f8.round(7).tolist()),
             field={p: field_number(p) for p in range(1, 7)}, odd_sums={p: str(odd_sum(p)) for p in range(1, 7)})
    return r


if __name__ == "__main__":
    r = main()
    if not (OUT / "loops.json").exists():                              # frozen by Protocol E: never overwritten
        (OUT / "loops.json").write_text(json.dumps(r, indent=1) + "\n")
    print(json.dumps(r, indent=1))
