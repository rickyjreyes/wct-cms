"""Mass wave or kinematic thresholds?  Fits of the (y, v) plane, historical pipeline file by file, event mixing, injections."""
from __future__ import annotations

import numpy as np

from constrained import CENTERS
from events import Muons
from histos import MAIN
from plane import V, Y, merge
from plane_fit import Plane, cell_wave, region, reweighted
from spectra import OMEGA, PHASE, best_k, histogram, locked, residual, scan

FIT = (4.0, 75.0)  # above psi(2S) and below the Z; the resonance windows inside are cut out
DEGREE = 4
VARIANTS = [(r, d) for r in ((4.0, 75.0), (4.0, 60.0), (12.0, 75.0)) for d in (2, 3, 4, 5, 6)]
G, U = np.cos(OMEGA * np.log(CENTERS) - PHASE), np.sin(OMEGA * np.log(CENTERS) - PHASE)


def pipeline(h, degree=7, low=2.0):
    """Historical robust fit in one file; fractional locked and quadrature waves (information weighted), phase and best k"""
    x, r, B, k = residual(CENTERS, h, degree)
    s = np.sqrt(B[k])
    u = np.exp(x) > low
    f = np.linalg.lstsq((np.c_[G[k], U[k], np.ones(k.sum())] * s[:, None])[u], r[u], rcond=None)[0]
    full = np.full(len(h), np.nan)
    full[k] = r / s
    b = best_k(x, r, 4, 12, 0.02)
    return dict(locked=float(f[0]), quadrature=float(f[1]), size=float(np.hypot(f[0], f[1])), q=float(locked(x, r)["q"]), phase=float(scan(x, r, np.array([OMEGA]))[1][0]), best_k=b[0]), full


def cells(z, sign, kind=("iso", "non")):
    return sum(z[f"{sign}_{a}_{b}"] for a in kind for b in ("main", "other")).astype(float)


def total(Z, sign, kind=("iso", "non")):
    return sum(cells(z, sign, kind) for z in Z)


def fitted(N, limits=FIT, degree=DEGREE, minimum=30):
    p = Plane(N, region(*limits), degree, minimum=minimum)
    e, s, g, keep = p.linear(cell_wave())
    a, b, _, k1 = p.linear(cell_wave()[:1])
    return p, dict(limits=limits, degree=degree, pairs=float(p.n.sum()), chi2=p.chi2, ndf=p.ndf, locked=float(a[0]), error=float(b[0]), quadrature=float(e[1]), quadrature_error=float(s[1]), free_gain=g, kept=float(k1[0]))


def per_file(Z, sign, p, N):
    """Pipeline in every file: data, and the same pairs reweighted to the structureless plane fit of the pooled sample"""
    out = []
    for z in Z:
        w, h, _ = reweighted(z[f"{sign}_key"], z[f"{sign}_n"], N, p.full(), p.use)
        (a, ra), (b, rb) = pipeline(h), pipeline(w)
        ok = np.isfinite(ra) & np.isfinite(rb)
        out.append(dict(data=a, model=b, correlation=float(np.corrcoef(ra[ok], rb[ok])[0, 1]), rms_data=float(np.std(ra[ok])), rms_difference=float(np.std((ra - rb)[ok]))))
    return out


def summary(rows):
    m = lambda who, k: float(np.median([r[who][k] for r in rows]))
    return {f"{w}_{k}": m(w, k) for w in ("data", "model") for k in ("locked", "quadrature", "size", "phase", "best_k")} | dict(correlation=float(np.median([r["correlation"] for r in rows])), rms_data=float(np.median([r["rms_data"] for r in rows])), rms_difference=float(np.median([r["rms_difference"] for r in rows])))


def inject(Z, sign, size, k=OMEGA, phase=PHASE):
    """The same files with every pair weighted by 1 + size cos(k ln m - phase) at its exact mass bin"""
    x = np.log(CENTERS)
    out = []
    for z in Z:
        w = 1 + size * np.cos(k * x - phase)
        key, n = z[f"{sign}_key"], z[f"{sign}_n"] * w[z[f"{sign}_key"] % 350]
        h = np.bincount(key // 350, n, (len(Y) - 1) * (len(V) - 1)).reshape(len(Y) - 1, len(V) - 1)
        out.append({f"{sign}_key": key, f"{sign}_n": n, "cells": h})
    return out


def mixed(path, rng, rounds=4, window=200):
    """Every opposite-sign pair keeps its first muon; the second is replaced by one of nearly the same pT from another event of
    the same trigger class.  Thresholds and momentum spectra stay, every true mass correlation is gone."""
    M = Muons(path)
    i, j = M.pairs()
    s = M.q[i] * M.q[j] < 0
    i, j = i[s], j[s]
    main = M.bits(*MAIN)[M.owner[i]]
    h = 0
    for c in (main, ~main):
        a, b = i[c], j[c]
        o = np.argsort(M.pt[b])
        a, b = a[o], b[o]
        for _ in range(rounds):
            t = np.argsort(np.arange(len(b)) + rng.uniform(0, window, len(b)))
            k = b[t]
            ok = M.owner[a] != M.owner[k]
            h = h + histogram(M.pair_mass(a[ok], k[ok]))[1]
    return h / rounds
