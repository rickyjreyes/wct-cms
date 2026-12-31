"""Identifiability, null distribution and sensitivity of the end-point pattern. No observed counts are used here.

Background: total prediction of CMS SUS-18-004 (arXiv:2111.06296, Table 4), missing momentum above 200 GeV, 137 fb^-1, as a smooth density in ln m.
Reference analysis: 5% wide bins from 1 to 60 GeV, 1% mass resolution, background terms constrained to 10% each.
Parts: asimov, tail, coverage.  Each writes one JSON file.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm

from pair_endpoints import RATIO, Fit, density, edges, levels

NAMES = ("2+", "2-", "3-", "3+")
CMS_EDGES = np.array([1., 4., 10., 20., 30., 50.])
CMS_BACKGROUND = np.array([[5.5, 17.8, 60.1, 44.3, 27.7], [2.7, 7.7, 23.8, 17.0, 11.6], [1.5, 5.2, 13.5, 8.8, 6.8]])   # total prediction by missing momentum
LUMI = 137.
E_BINS = edges(1., 60., 84)
SCAN = np.geomspace(2., 40., 61)


def background(e=E_BINS, lumi=LUMI):
    """Monotone cubic through the cumulative prediction in ln m, extended to 60 GeV at the last density."""
    b = CMS_BACKGROUND.sum(0)
    u = np.log(np.r_[CMS_EDGES, 60.])
    c = np.r_[0, np.cumsum(np.r_[b, b[-1] / np.log(50 / 30) * np.log(60 / 50)])]
    return np.diff(PchipInterpolator(u, c)(np.log(e))) * lumi / LUMI


_T = {}


def template(E, names=NAMES):
    key = (round(float(E), 9), names)
    if key not in _T:
        _T[key] = levels(E, E_BINS, names=names)
    return _T[key]


def scan(fit, n, grid=SCAN):
    """Test statistic for any ring: 2 (best background-only - best over level energy and four yields)."""
    f0 = fit.nll(n, np.zeros((0, len(n))))[0]
    q = np.array([2 * (f0 - fit.nll(n, template(E))[0]) for E in grid])
    return q.max(), grid[q.argmax()], q


def profile_two(fit, n, E1, r):
    """Two levels (2+ and 2-) with end points E1 and r E1."""
    S = np.array([density("2+", E1, E_BINS), density("2-", r * E1, E_BINS)])
    return fit.nll(n, S)


def info(b, S_of, y, width=.1):
    """Expected information for yields, log end points and the three background terms."""
    t = np.linspace(-1, 1, len(b))
    k = len(y)
    x0 = np.zeros(k)
    S0 = S_of(x0)
    rows = list(S0)
    for i in range(k):
        d = np.zeros(k); d[i] = 1e-3
        rows.append((y @ S_of(d) - y @ S_of(-d)) / 2e-3)
    rows += [b, b * t, b * t * t]
    A = np.array(rows)
    m = b + y @ S0
    F = (A / m) @ A.T
    F[-3:, -3:] += np.eye(3) / width ** 2
    return F


def asimov(out):
    r = dict(background_total=float(background().sum()), existence=[], ratio=[], pattern=[], degeneracy=[])
    for lumi in (137., 450., 3000.):
        b = background(lumi=lumi)
        fit = Fit(b)
        for E in (3., 5., 10., 15.):
            for name in ("2+", "2-"):                                 # one level alone, position known
                S = np.array([density(name, E * RATIO[name], E_BINS)])
                need = {}
                for z in (3, 4, 5, 6):
                    lo, hi = 0., 5000.
                    for _ in range(40):
                        y = (lo + hi) / 2
                        n = b + y * S[0]
                        q = 2 * (fit.nll(n, S[:0])[0] - fit.nll(n, S)[0])
                        lo, hi = (y, hi) if q < z * z else (lo, y)
                    need[str(z)] = hi
                r["existence"].append(dict(lumi=lumi, E=E, level=name, pairs_needed_local=need))
    for lumi in (137., 3000.):
        b = background(lumi=lumi)
        for E in (5., 10.):
            for N in (30, 100, 300, 1000, 3000, 10000, 30000, 100000):
                y = np.full(4, N / 4)
                S_of = lambda d: np.array([density(m, E * RATIO[m] * np.exp(x), E_BINS) for m, x in zip(NAMES, d)])
                C = np.linalg.inv(info(b, S_of, y))
                var = lambda j: C[4 + j, 4 + j] + C[4, 4] - 2 * C[4, 4 + j]
                S2 = lambda d: np.array([density(m, E * RATIO[m] * np.exp(x), E_BINS) for m, x in zip(NAMES[:2], d)])
                C2 = np.linalg.inv(info(b, S2, np.full(2, N / 2)))
                r["ratio"].append(dict(lumi=lumi, E=E, pairs=N, sd_log_ratio_two_levels=float((C2[2, 2] + C2[3, 3] - 2 * C2[2, 3]) ** .5),
                                       sd_log_ratios_four_levels=[float(var(j) ** .5) for j in (1, 2, 3)], sd_log_E=float(C[4, 4] ** .5)))
    # how much of the second level can be absorbed by moving and rescaling the first one
    b = background(lumi=3000.)
    for E in (5., 10.):
        for N in (100, 300, 1000, 3000, 10000):
            fit = Fit(b)
            n = b + N / 2 * (density("2+", E, E_BINS) + density("2-", E * RATIO["2-"], E_BINS))
            two = profile_two(fit, n, E, RATIO["2-"])[0]
            one = min(fit.nll(n, np.array([density(k, x, E_BINS)]))[0] for k in ("2+", "2-") for x in np.geomspace(.8 * E, 1.6 * E, 60))
            rival = {str(q): 2 * (min(profile_two(fit, n, x, q)[0] for x in np.geomspace(.6 * E, 1.5 * E, 60)) - two) for q in (1.5, 1.658, 1.936, 2.0)}
            r["pattern"].append(dict(lumi=3000., E=E, pairs=N, q_second_level=2 * (one - two), q_rival_ratio=rival))
    json.dump(r, open(out, "w"), indent=1)
    return r


def tail(out, seed, toys=350):
    """Global null distribution of the scan statistic down to 6 sigma: toys from a mixture of ring signals, weighted back to background only."""
    b = background()
    fit, rng = Fit(b), np.random.default_rng(seed)
    grid = SCAN
    rows = []
    direct = [float(scan(fit, rng.poisson(b * np.exp((fit.w * rng.normal(size=3)) @ fit.T)))[0]) for _ in range(toys)]
    hyp = [(E, j) for E in grid for j in range(4) if density(NAMES[j], E * RATIO[NAMES[j]], E_BINS).sum() > .5]
    for z in (4., 5.5):
        S = []
        for E, j in hyp:                                              # strength with expected local significance z
            t = template(E)[j]
            lo, hi = 0., 2000.
            for _ in range(30):
                y = (lo + hi) / 2
                n = b + y * t
                lo, hi = (y, hi) if 2 * np.sum(n * np.log(n / b) - y * t) < z * z else (lo, y)
            S.append(hi * t)
        S = np.array(S)
        for _ in range(toys):
            i = rng.integers(len(S))
            ba = b * np.exp((fit.w * rng.normal(size=3)) @ fit.T)     # the background itself varies within its uncertainty
            L = np.log1p(S / ba)
            n = rng.poisson(ba + S[i])
            lw = L @ n - S.sum(1)
            top = lw.max()
            w = np.exp(-top) / np.mean(np.exp(lw - top))
            rows.append((z, float(scan(fit, n)[0]), float(w)))
    json.dump(dict(seed=seed, direct=direct, weighted=rows), open(out, "w"))


def coverage(out, seed, toys=60):
    """Injection and recovery of the level energy with four free yields; 68% and 95% intervals from the likelihood ratio."""
    rng, r = np.random.default_rng(seed), []
    for lumi, E, y in ((3000., 5., np.array([300, 300, 150, 150.])), (3000., 10., np.array([600, 600, 300, 300.])), (450., 8., np.array([40, 40, 20, 20.]))):
        b = background(lumi=lumi)
        fit = Fit(b)
        g = E * np.exp(np.linspace(-.45, .45, 61))
        c = dict(lumi=lumi, E=E, yields=y.tolist(), best=[], in68=0, in95=0, toys=toys, total=[])
        for _ in range(toys):
            m = (b + y @ template(E)) + b * ((fit.w * rng.normal(size=3)) @ fit.T)
            n = rng.poisson(np.maximum(m, 0))
            f = np.array([fit.nll(n, template(x)) for x in g], object)
            v = np.array([a for a, _ in f], float)
            k = int(v.argmin())
            true = fit.nll(n, template(E))[0]
            c["in68"] += int(2 * (true - v[k]) < 1)
            c["in95"] += int(2 * (true - v[k]) < 3.841)
            c["best"].append(float(g[k])); c["total"].append(float(f[k][1][:4].sum()))
        r.append(c)
    json.dump(r, open(out, "w"))


if __name__ == "__main__":
    part, out = sys.argv[1:3]
    if part == "asimov":
        print(json.dumps(asimov(out))[:3000])
    else:
        dict(tail=tail, coverage=coverage)[part](out, *(int(x) for x in sys.argv[3:]))
