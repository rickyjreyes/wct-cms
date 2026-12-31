"""Protocol F, test F1: does the reconstructed mass of a dimuon resonance drift with its momentum?

A confined state of the bare preferred-frame action has E^2 = M^2 + kappa p^2 with kappa = (rest energy)/(inertia) in units where light has speed 1.
The mass rebuilt from the two muons is m^2 = E^2 - p^2 = M^2 - (1 - kappa) p^2. Relativity: kappa = 1.
For each resonance: events in bins of total momentum p, peak position from a binned likelihood fit, then a straight line in p^2.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

MU = .1056583755
P_EDGES = (20., 40., 60., 90., 130., 200., 400.)
PEAKS = dict(jpsi=dict(mass=3.0969, window=(2.85, 3.35), bins=50, lines=((1., 1.),)),
             upsilon=dict(mass=9.4604, window=(8.6, 11.2), bins=65, lines=((1., 1.), (10.0234 / 9.4604, .3), (10.3551 / 9.4604, .15))),
             z=dict(mass=91.1880, window=(80., 102.), bins=88, lines=((1., 1.),), width=2.4955))
MIN_EVENTS = 1000
SCALE = 2e-3                                                          # muon momentum scale, independent in every bin


def pairs(path):
    d = np.load(path, allow_pickle=True)
    n = d["n"].astype(int)
    start = np.r_[0, np.cumsum(n)[:-1]][n >= 2]
    pt, eta, phi, q = (d["Muon_" + k].astype(float) for k in ("pt", "eta", "phi", "charge"))
    i, j = start, start + 1                                           # muons are stored in order of transverse momentum
    keep = q[i] * q[j] < 0
    i, j = i[keep], j[keep]
    v = [np.array([pt[k] * np.cos(phi[k]), pt[k] * np.sin(phi[k]), pt[k] * np.sinh(eta[k])]) for k in (i, j)]
    e = [np.sqrt((x ** 2).sum(0) + MU ** 2) for x in v]
    P = v[0] + v[1]
    p2 = (P ** 2).sum(0)
    return np.sqrt(np.maximum((e[0] + e[1]) ** 2 - p2, 0)), np.sqrt(p2)


def peak_fit(m, spec):
    lo, hi = spec["window"]
    c, e = np.histogram(m, spec["bins"], (lo, hi))
    x, h = (e[1:] + e[:-1]) / 2, e[1] - e[0]
    u = (x - lo) / (hi - lo) * 2 - 1
    M0, N = spec["mass"], c.sum()
    fine = np.arange(-60, 61) / 60 * 12.

    def model(t):
        M, s = M0 * (1 + t[0] / 1000), M0 * np.exp(t[1])
        y = 0
        for r, a in spec["lines"]:
            w = 1. if r == 1. else np.exp(t[4 + spec["lines"].index((r, a))])
            if "width" in spec:
                g = np.exp(-.5 * (fine[:, None] / 3) ** 2)
                g = g / g.sum()
                f = (g / ((x - M * r - fine[:, None] * s / 3) ** 2 + spec["width"] ** 2 / 4)).sum(0) * spec["width"] / 2 / np.pi
            else:
                z = (x - M * r) / (s * r)
                f = (.8 * np.exp(-.5 * z * z) + .2 / 2.5 * np.exp(-.5 * (z / 2.5) ** 2)) / (s * r * np.sqrt(2 * np.pi))
            y = y + w * f
        b = np.exp(t[3] * u)
        return N * h * (np.exp(t[2]) * y + b / (hi - lo)) / (1 + 0) * np.exp(-np.log1p(np.exp(t[2])))

    def nll(t):
        q = np.maximum(model(t) * np.exp(t[-1]), 1e-9)
        return float(np.sum(q - c * np.log(q)))
    k = len(spec["lines"])
    t0 = np.r_[0., np.log(.012 if "width" not in spec else .012), 0., 0., [np.log(a) for _, a in spec["lines"][1:]], 0.]
    if k > 1:
        t0 = np.r_[0., np.log(.012), 0., 0., 0., [np.log(a) for _, a in spec["lines"][1:]], 0.]
    best = None
    for s0 in (0., -3., 3.):
        t = t0.copy()
        t[0] = s0
        o = minimize(nll, t, method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-5, fatol=1e-6, adaptive=True))
        o = minimize(nll, o.x, method="BFGS")
        if best is None or o.fun < best.fun:
            best = o
    # error of the position from the profile curvature
    f0, d = best.fun, .2

    def prof(a):
        g = lambda v: nll(np.r_[a, v])
        return minimize(g, best.x[1:], method="BFGS").fun
    c2 = (prof(best.x[0] + d) + prof(best.x[0] - d) - 2 * f0) / d ** 2
    q = model(best.x) * np.exp(best.x[-1])
    return dict(M=float(M0 * (1 + best.x[0] / 1000)), error=float(M0 / 1000 / np.sqrt(max(c2, 1e-12))), events=int(N), chi2=float(np.sum((c - q) ** 2 / np.maximum(q, 1))), bins=len(c))


def run(files):
    m, p = (np.concatenate(v) for v in zip(*(pairs(f) for f in files)))
    out = {}
    for name, spec in PEAKS.items():
        rows = []
        for a, b in zip(P_EDGES, P_EDGES[1:]):
            s = (p >= a) & (p < b) & (m > spec["window"][0]) & (m < spec["window"][1])
            if s.sum() < MIN_EVENTS:
                continue
            r = peak_fit(m[s], spec)
            r.update(p=[a, b], p2=float((p[s] ** 2).mean()))
            rows.append(r)
        o = dict(rows=rows)
        if len(rows) >= 3:
            x = np.array([r["p2"] for r in rows])
            y = np.array([r["M"] ** 2 for r in rows])
            e = np.array([2 * r["M"] * np.hypot(r["error"], SCALE * r["M"]) for r in rows])
            A = np.vstack([np.ones_like(x), x]).T / e[:, None]
            C = np.linalg.inv(A.T @ A)
            v = C @ A.T @ (y / e)
            o.update(kappa_minus_1=float(v[1]), error=float(C[1, 1] ** .5), M2=float(v[0]), chi2=float(np.sum((y - v[0] - v[1] * x) ** 2 / e ** 2)), dof=len(x) - 2)
        out[name] = o
    return dict(files=[Path(f).name for f in files], pairs=int(len(m)), resonances=out)


if __name__ == "__main__":
    r = run(sys.argv[2:])
    json.dump(r, open(sys.argv[1], "w"), indent=1)
