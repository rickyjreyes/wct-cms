"""The measurable distribution of a relativistic ring at rest: soft lepton pairs with missing momentum whose mass spectrum ends at the ring levels.

Chain: action (tied_string) -> stable neutral ring (its winding is conserved, so it leaves the detector unseen) -> levels E_j -> E2, M2, M3, M4 photons ->
lepton pairs of mass up to E_j. Level energies are E x (1, sqrt(5/3), 2 sqrt 2, sqrt 10): one free energy E for four end points.
Not derived: how often each level is produced. These four yields are free and non-negative.

density()   spectrum of one level per unit ln m, normalised, smeared by the mass resolution
Fit         extended binned likelihood: levels + smooth background with constrained normalisation, log-slope and log-curvature
"""
import json
import sys

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.stats import norm

from photon_transitions import LEVELS, pair_spectrum

RATIO = {name: float((s2 / LEVELS[0][3]) ** .5) for name, _, _, s2 in LEVELS}
THEORY = {"2+": 0., "2-": .005, "3-": .015, "3+": .015}               # relative error of the ratios allowed for finite rings (n of 10 or more)
RIVALS = {"relativistic ring at rest": 1.290994, "bare functional, second order in time": 1.658, "ring turning at light speed": 2.0, "liquid drop": 1.936492,
          "first-order law (square of the ring)": 5 / 3}


def edges(lo, hi, bins):
    return np.geomspace(lo, hi, bins + 1)


def density(name, E, e, mu=.105658, res=.01, fine=16):
    """Fraction of the pairs of one level in each bin of e."""
    kind, p = {n: (k, q) for n, k, q, _ in LEVELS}[name]
    u = np.log(np.maximum(e, 1e-9))
    d = np.diff(u).min() / fine
    g = np.arange(np.log(2 * mu), np.log(max(E, 2.02 * mu)) + 6 * res + d, d)
    s = pair_spectrum(kind, p, np.exp(g), E, mu)
    if s.sum() == 0:
        return np.zeros(len(e) - 1)
    if res > 0:
        k = np.arange(-int(5 * res / d) - 1, int(5 * res / d) + 2) * d
        w = np.exp(-.5 * (k / res) ** 2)
        s = np.convolve(s, w / w.sum(), "same")
    c = np.r_[0, np.cumsum(s)] / s.sum()
    return np.diff(np.interp(u, np.r_[g[0] - d / 2, g + d / 2], c))


def bounded_step(H, g, x, k):
    """Exact minimiser d of g d + d H d / 2 with x + d >= 0 for the first k entries (at most 2^k active sets, k is 4 or less)."""
    best, out = np.inf, None
    N = len(x)
    order = sorted(range(1 << k), key=lambda s: bin(s).count("1"))
    for s in order:
        act = np.array([bool(s >> i & 1) for i in range(k)] + [False] * (N - k))
        d = np.where(act, -x, 0.)
        fr = ~act
        d[fr] = np.linalg.solve(H[np.ix_(fr, fr)], -(g + H @ d)[fr])
        if (x[:k] + d[:k] < -1e-12).any():
            continue
        if ((g + H @ d)[act] >= -1e-9).all():
            return d
        v = g @ d + d @ H @ d / 2
        if v < best:
            best, out = v, d
    return out


class Fit:
    """Poisson likelihood with templates S (levels in rows) and background b (1 + a0 + a1 t + a2 t^2), a ~ N(0, width)."""

    def __init__(self, b, width=(.1, .1, .1)):
        t = np.linspace(-1, 1, len(b))
        self.b, self.T, self.w = np.asarray(b, float), np.array([t * 0 + 1, t, t * t]), np.asarray(width, float)

    def nll(self, n, S, tol=1e-10):
        """Profile over yields >= 0 and the three background terms by Newton steps on the bounded quadratic model. Convex problem, so the minimum is unique."""
        A = np.vstack([S, self.b * self.T]) if len(S) else self.b * self.T
        k = len(S)
        x = np.zeros(len(A))
        if k:
            x[:k] = max(1e-3, n.sum() - self.b.sum()) / k
        P = np.r_[np.zeros(k), 1 / self.w ** 2]

        def val(x):
            m = self.b + x @ A
            return np.inf if (m <= 0).any() else float(np.sum(m - n * np.log(m)) + .5 * np.sum(P * x * x))
        f = val(x)
        for _ in range(200):
            m = self.b + x @ A
            g = A @ (1 - n / m) + P * x
            H = (A * (n / m ** 2)) @ A.T + np.diag(P) + 1e-12 * np.eye(len(x))
            d = bounded_step(H, g, x, k)
            a = 1.
            while a > 1e-12:
                y = x + a * d
                y[:k] = np.maximum(y[:k], 0)
                fy = val(y)
                if fy <= f + 1e-14:
                    break
                a /= 2
            done = f - fy < tol
            x, f = y, fy
            if done:
                break
        return f, x


def levels(E, e, res=.01, names=("2+", "2-", "3-", "3+"), ratio=None, mu=.105658):
    r = ratio or RATIO
    return np.array([density(n, E * r[n], e, mu=mu, res=res) for n in names])


def information(b, S, y):
    """Expected information on the yields and the log level energy, at given yields: S(E) -> templates."""
    S0, S1 = S(1e-3), S(-1e-3)
    dE = y @ (S0 - S1) / 2e-3
    m = b + y @ ((S0 + S1) / 2)
    A = np.vstack([(S0 + S1) / 2, dE])
    return (A / m) @ A.T
