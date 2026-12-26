"""Detector-constrained dimuon background for the triggered, isolated, plateau selection.

mu(m) = [ a DY(m) + b HF(m) ] exp(P_d(ln m)) [1 + e_c g_c(m) + e_s g_s(m)]
DY  CMS-simulated Drell-Yan passing the same selection (thresholds, acceptance, resolution, photon radiation, gamma*/Z shape)
HF  opposite-sign pairs in the anti-isolated sideband of the same data-taking files
P_d Chebyshev polynomial without constant term, d = 0 to 4: selection efficiency, isolation transfer, missing QCD orders, ttbar
chi2 with Poisson variance of the model plus the statistical variance of both templates.
"""
from __future__ import annotations

import json

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import least_squares

from spectra import OMEGA, PHASE, histogram

XSEC = {"dy10": 18610.0, "dy50": 6077.22}  # pb; only their ratio matters
CENTERS, _, WIDTHS = histogram([5.0])
X = np.log(CENTERS)
RANGE = (CENTERS > 12) & (CENTERS < 120) & ~((CENTERS >= 80) & (CENTERS <= 100))


def load(path):
    with np.load(path) as z:
        d = {k: z[k] for k in z.files if k != "meta"}
        d["meta"] = json.loads(str(z["meta"]))
    return d


def drell_yan(d10, d50, key="iso_os"):
    """Simulated spectrum in units of one 50-GeV-sample event, and its variance"""
    n = {k: sum(a["stop"] - a["start"] for a in d["meta"]) for k, d in (("dy10", d10), ("dy50", d50))}
    r = (XSEC["dy10"] / n["dy10"]) / (XSEC["dy50"] / n["dy50"])
    return d50[key] + r * d10[key], d50[key] + r * r * d10[key]


def wave(k=OMEGA, phase=PHASE):
    """In-phase and quadrature waves"""
    return np.cos(k * X - phase), np.sin(k * X - phase)


class Fit:
    def __init__(self, n, dy, hf, degree, waves=(), use=RANGE):
        self.n, self.dy, self.hf, self.d, self.use = n[use].astype(float), (dy[0][use], dy[1][use]), hf[use].astype(float), degree, use
        x = X[use]
        self.P = chebvander(2 * (x - x[0]) / (x[-1] - x[0]) - 1, degree)[:, 1:]
        self.G = np.array([w[use] for w in waves]).T if len(waves) else np.zeros((len(x), 0))
        self.nw = len(waves)

    def parts(self, p):
        s = np.exp(np.clip(self.P @ p[2:2 + self.d], -20, 20))
        a, b = np.exp(p[0]), np.exp(np.clip(p[1], -30, 10))
        w = 1 + self.G @ p[2 + self.d:]
        mu = np.maximum((a * self.dy[0] + b * self.hf) * s * w, 1e-6)
        return mu, (a * a * self.dy[1] + b * b * self.hf) * (s * w) ** 2

    def run(self, start=None):
        def f(p):
            mu, v = self.parts(p)
            return (self.n - mu) / np.sqrt(mu + v)
        best = None
        for b0 in ((-1.5, -3.5) if start is None else (None,)):
            p0 = np.r_[np.log(self.n[-20:].sum() / self.dy[0][-20:].sum()), b0, np.zeros(self.d + self.nw)] if start is None else start
            r = least_squares(f, p0, x_scale="jac", max_nfev=300)
            best = r if best is None or r.cost < best.cost else best
        self.p, self.chi2, self.ndf = best.x, 2 * best.cost, len(self.n) - len(best.x)
        self.cov = np.linalg.pinv(best.jac.T @ best.jac)
        self.pull = best.fun
        return self

    @property
    def amp(self):
        return self.p[len(self.p) - self.nw:], np.sqrt(np.diag(self.cov))[len(self.p) - self.nw:]

    def linear(self, waves):
        """Amplitudes, errors and chi2 gain of extra multiplicative waves, all background parameters profiled (linearized at the fit)"""
        mu, v = self.parts(self.p)
        J = -np.c_[mu, np.exp(self.p[1]) * self.hf * mu / (np.exp(self.p[0]) * self.dy[0] + np.exp(self.p[1]) * self.hf), mu[:, None] * self.P]
        w = 1 / np.sqrt(mu + v)
        Q = np.linalg.qr(J * w[:, None])[0]
        A = np.array([g[self.use] for g in waves]).T * (mu * w)[:, None]
        A, r = A - Q @ (Q.T @ A), (self.n - mu) * w
        r = r - Q @ (Q.T @ r)
        C = np.linalg.pinv(A.T @ A)
        e = C @ (A.T @ r)
        return e, np.sqrt(np.diag(C)), float(e @ (A.T @ r))
