"""Poisson fit of the (y, v) plane without any structure in the pair mass:

    ln N(y, v) = a(y) + b(v) + sum_{p,q>=1, p+q<=D} c_pq P_p(y) P_q(v)            a, b: one free value per bin

a absorbs every pT threshold and trigger turn-on, b every angular effect; the c_pq are smooth correlations.  A mass wave
1 + e cos(k ln m - phi) with 2 ln m = ln 2 + y + v is a rapidly varying function of y + v and cannot be written this way.
"""
from __future__ import annotations

import numpy as np
from numpy.polynomial.legendre import legval

from plane import STEP, V, Y
from spectra import MASKS, OMEGA, PHASE

YC, VC = (Y[1:] + Y[:-1]) / 2, (V[1:] + V[:-1]) / 2
S2 = np.log(2) + YC[:, None] + VC[None]  # 2 ln m at the cell centre; the cell covers +- STEP
LNM = S2 / 2


def region(low, high, masks=MASKS):
    lo, hi = np.exp(LNM - STEP / 2), np.exp(LNM + STEP / 2)
    ok = (lo >= low) & (hi <= high)
    for a, b in masks:
        ok &= (hi <= a) | (lo >= b)
    return ok


def cell_wave(k=OMEGA, phase=PHASE):
    """Average of cos and sin over the triangular ln m distribution of a cell (half width STEP/2)"""
    s = np.sinc(k * STEP / 4 / np.pi) ** 2
    return s * np.cos(k * LNM - phase), s * np.sin(k * LNM - phase)


class Plane:
    def __init__(self, N, use, degree, offset=None, minimum=1):
        self.shape, self.degree = N.shape, degree
        # rows and columns with too few pairs carry no information
        use = use.copy()
        for _ in range(10):
            use &= (np.where(use, N, 0).sum(1) >= minimum)[:, None] & (np.where(use, N, 0).sum(0) >= minimum)[None]
        self.use, self.n = use, N[use].astype(float)
        i, j = np.nonzero(use)
        self.i, self.j = i, j
        ri, self.ii = np.unique(i, return_inverse=True)
        rj, self.jj = np.unique(j, return_inverse=True)
        self.ni, self.nj = len(ri), len(rj)
        ty, tv = (2 * (c - c[r[0]]) / (c[r[-1]] - c[r[0]]) - 1 for c, r in ((YC, ri), (VC, rj)))
        P = lambda t, p: legval(t, np.eye(p + 1)[p])
        self.C = np.array([P(ty, p)[i] * P(tv, q)[j] for p in range(1, degree) for q in range(1, degree) if p + q <= degree]).T.reshape(len(i), -1)
        self.off = np.zeros(len(i)) if offset is None else offset[use]
        self.fit()

    def normal(self, w, X):
        """X' w X for the design [a | b | X] and helper to solve it (b fixed in one bin by the pseudo-inverse)"""
        p, q, r = self.ni, self.nj, X.shape[1]
        M = np.zeros((p + q + r, p + q + r))
        M[np.arange(p), np.arange(p)] = np.bincount(self.ii, w, p)
        M[p + np.arange(q), p + np.arange(q)] = np.bincount(self.jj, w, q)
        G = np.zeros((p, q)); np.add.at(G, (self.ii, self.jj), w)
        M[:p, p:p + q] = G; M[p:p + q, :p] = G.T
        for t in range(r):
            M[:p, p + q + t] = M[p + q + t, :p] = np.bincount(self.ii, w * X[:, t], p)
            M[p:p + q, p + q + t] = M[p + q + t, p:p + q] = np.bincount(self.jj, w * X[:, t], q)
        M[p + q:, p + q:] = (X * w[:, None]).T @ X
        return M

    def right(self, w, z, X):
        return np.r_[np.bincount(self.ii, w * z, self.ni), np.bincount(self.jj, w * z, self.nj), X.T @ (w * z)]

    def apply(self, c, X):
        return c[self.ii] + c[self.ni + self.jj] + X @ c[self.ni + self.nj:]

    def fit(self):
        eta = np.log(self.n + 0.5)
        dev = np.inf
        for _ in range(60):
            mu = np.exp(eta)
            z = eta - self.off + (self.n - mu) / mu
            M = self.normal(mu, self.C)
            M[np.diag_indices(len(M))] += 1e-9 * np.diag(M).max() * 1e-3 + 1e-6
            c = np.linalg.solve(M, self.right(mu, z, self.C))
            eta = np.clip(self.off + self.apply(c, self.C), -30, 30)
            mu = np.exp(eta)
            d = 2 * np.sum(mu - self.n + np.where(self.n > 0, self.n * np.log(np.maximum(self.n, 1) / mu), 0))
            if abs(dev - d) < 1e-6 * abs(d):
                break
            dev = d
        self.coef, self.mu, self.deviance = c, mu, d
        self.r = (self.n - mu) / np.sqrt(mu)
        self.chi2, self.ndf = float(np.sum(self.r**2)), len(self.n) - (self.ni + self.nj - 1 + self.C.shape[1])
        self.dispersion = max(self.chi2 / self.ndf, 1.0)

    def score(self, waves):
        """Score vector and information of multiplicative structures with the whole background profiled, and the raw information"""
        G = np.array([g[self.use] for g in waves]).T
        G = G - (self.mu[:, None] * G).sum(0) / self.mu.sum()
        M = self.normal(self.mu, self.C)
        M[np.diag_indices(len(M))] += 1e-6
        R = np.column_stack([self.right(self.mu, G[:, t], self.C) for t in range(G.shape[1])])
        F = (G * self.mu[:, None]).T @ G
        I = F - R.T @ np.linalg.solve(M, R)
        u = G.T @ (self.n - self.mu) - R.T @ np.linalg.solve(M, self.right(self.mu, (self.n - self.mu) / self.mu, self.C))
        return u, I, np.diag(F)

    def linear(self, waves):
        """Amplitude, error (scaled with the dispersion), chi2 gain / dispersion, share of sensitivity kept"""
        u, I, F = self.score(waves)
        C = np.linalg.inv(I)
        e = C @ u
        return e, np.sqrt(np.diag(C) * self.dispersion), float(e @ u) / self.dispersion, np.sqrt(np.diag(I) / F)

    def full(self):
        out = np.zeros(self.shape)
        out[self.use] = self.mu
        return out


def reweighted(key, count, data, model, use):
    """Historical mass histogram after giving every pair in the fitted cells the weight model/data of its cell; exact masses are kept.
    Cells of the fit without pairs hold a negligible expectation, which is returned as a share."""
    cell, b = key // 350, key % 350
    w = np.where(use & (data > 0), model / np.maximum(data, 1), 1.0).ravel()[cell]
    lost = model[use & (data == 0)].sum() / max(model[use].sum(), 1)
    return np.bincount(b, count * w, 350), np.bincount(b, count, 350).astype(float), float(lost)
