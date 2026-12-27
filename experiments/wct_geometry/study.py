"""Development study on the four files that were already open: background families, wave amplitudes, power, false positives, injections."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.interpolate import BSpline
from scipy.stats import chi2

from constrained import CENTERS, RANGE, WIDTHS, X, Fit, drell_yan, load, wave
from spectra import ROOT

AUDIT = ROOT / "audit/2026-12-26-geometry"
HISTORICAL = 0.123  # fractional size of the locked wave in the historical residual, all four files, all entries
K_GEO = 7.919  # Protocol A primary frequency
DEV = ("H1", "H2", "G1", "G2")
SEED = 20261226


def templates(cut="20_10", labels=DEV, folder=AUDIT / "histograms/pairpt"):
    """Data, calibrated Drell-Yan (value, variance), heavy-flavour template, all in the 350 mass bins"""
    D = [load(folder / f"{i}.npz") for i in labels]
    mc = [load(folder / f"{i}.npz") for i in ("dy10", "dy50")]
    d = sum(z[cut + "_iso_os"] for z in D).astype(float)
    h = sum(z[cut + "_anti_os"] for z in D).sum(1).astype(float)
    M, V = drell_yan(*mc, key=cut + "_iso_os")
    Z = (CENTERS > 80) & (CENTERS < 100)
    w = d[Z].sum(0) / M[Z].sum(0) / (d[Z].sum() / M[Z].sum())
    return d.sum(1), (M @ w, V @ w**2), h, w


class Linear:
    """Generalized linear fit n = B b with Gaussian weights from a pilot mean; used for the purely smooth families"""

    def __init__(self, n, design, use=RANGE, offset=None):
        # log link, iteratively reweighted
        y, A = n[use].astype(float), design[use]
        o = np.log(WIDTHS[use]) if offset is None else np.log(offset[use])
        eta = np.log(np.maximum(y, 1))
        for _ in range(50):
            mu = np.exp(eta)
            z = eta - o + (y - mu) / mu
            s = np.sqrt(mu)[:, None]
            b = np.linalg.lstsq(A * s, z * s[:, 0], rcond=None)[0]
            new = o + A @ b
            done = np.max(abs(new - eta)) < 1e-10
            eta = new
            if done:
                break
        self.b, self.mu, self.use, self.A = b, np.exp(eta), use, A
        self.r = (y - self.mu) / np.sqrt(self.mu)
        self.chi2, self.ndf = float(self.r @ self.r), len(y) - A.shape[1]

    def linear(self, waves):
        s = np.sqrt(self.mu)[:, None]
        Q = np.linalg.qr(self.A * s)[0]
        G = np.array([g[self.use] for g in waves]).T * s
        A = G - Q @ (Q.T @ G)
        C = np.linalg.pinv(A.T @ A)
        e = C @ (A.T @ self.r)
        return e, np.sqrt(np.diag(C)), float(e @ (A.T @ self.r))


def cheb(d):
    x = X[RANGE]
    return chebvander(2 * (X - x[0]) / (x[-1] - x[0]) - 1, d)


def spline(k):
    """Cubic B-splines with k equal intervals in ln m"""
    x = X[RANGE]
    t = np.r_[[x[0]] * 3, np.linspace(x[0], x[-1], k + 1), [x[-1]] * 3]
    return np.nan_to_num(BSpline.design_matrix(np.clip(X, x[0], x[-1]), t, 3).toarray())


def zline():
    """Relativistic Breit-Wigner term of the gamma*/Z lineshape, no detector"""
    m = CENTERS
    return m**3 / ((m * m - 91.1876**2) ** 2 + (m * m * 2.4952 / 91.1876) ** 2) * 91.1876


def summary(f, waves=wave()):
    e1, s1, g1 = f.linear(waves[:1])
    e2, s2, g2 = f.linear(waves)
    eg, sg, gg = f.linear(wave(K_GEO, 0.0))
    return dict(chi2=f.chi2, ndf=f.ndf, p=float(chi2.sf(f.chi2, f.ndf)), locked=[float(e1[0]), float(s1[0])], locked_gain=g1,
                free=[float(v) for v in np.r_[e2, s2]], free_gain=g2, geometric_amplitude=float(np.hypot(*eg)), geometric_gain=gg)


def families(n, dy, hf):
    out = {}
    for d in range(5):
        out[f"simulation+HF, d={d}"] = Fit(n, dy, hf, d).run()
    for d in (3, 5, 7, 9, 12, 15):
        out[f"polynomial, degree {d}"] = Linear(n, cheb(d))
    for k in (4, 8, 12, 16, 24):
        out[f"spline, {k} intervals"] = Linear(n, spline(k))
    for d in (3, 5, 7):
        out[f"gamma*/Z formula x polynomial, degree {d}"] = Linear(n, cheb(d), offset=(1 / CENTERS**3 + 1.1e-4 * zline()) * WIDTHS)
    return out


def retention(f):
    """Error on the locked wave divided by its error with a completely known background"""
    mu = f.mu if isinstance(f, Linear) else f.parts(f.p)[0]
    g = wave()[0][RANGE]
    return float(1 / np.sqrt((mu * g * g).sum()) / f.linear(wave()[:1])[1][0])


def toys(rng, gen, make, eps, count):
    """Mean estimate, false-positive or detection rate at 2-sided 1% for a given generator spectrum"""
    g = wave()[0]
    est = []
    for _ in range(count):
        n = rng.poisson(np.maximum(gen * (1 + eps * g), 0))
        e, s, _ = make(n).linear(wave()[:1])
        est.append((e[0], s[0]))
    est = np.array(est)
    return dict(injected=eps, mean=float(est[:, 0].mean()), spread=float(est[:, 0].std()), error=float(est[:, 1].mean()), rate_1pct=float((abs(est[:, 0]) > 2.5758 * est[:, 1]).mean()), toys=count)


def full(f):
    out = np.zeros(len(CENTERS))
    out[RANGE] = f.mu if isinstance(f, Linear) else f.parts(f.p)[0]
    return out


def main(count=100):
    out = dict(historical_fraction=HISTORICAL, k_geometric=K_GEO)
    for cut in ("20_10", "25_15"):
        n, dy, hf, w = templates(cut)
        F = families(n, dy, hf)
        out[cut] = {k: summary(f) | dict(retention=retention(f)) for k, f in F.items()}
        out[cut + "_pair_pt_weights"] = w.tolist()
        if cut == "20_10":
            keep = n, dy, hf, F
    n, dy, hf, F = keep
    for l in DEV:  # stability by file, common simulation weights
        z = load(AUDIT / f"histograms/pairpt/{l}.npz")
        out.setdefault("files", {})[l] = {f"d={d}": summary(Fit(z["20_10_iso_os"].sum(1), dy, z["20_10_anti_os"].sum(1), d).run()) for d in (1, 2, 3)}
    rng = np.random.default_rng(SEED)
    # generators: the best conventional fit, and spectra that the fitted model does NOT contain
    gens = {"simulation d=2": full(F["simulation+HF, d=2"]), "spline 12 of the data": full(F["spline, 12 intervals"])}
    gens["simulation d=4"] = full(F["simulation+HF, d=4"])
    fits = {"simulation+HF, d=1": lambda y: Fit(y, dy, hf, 1).run(F["simulation+HF, d=1"].p), "simulation+HF, d=2": lambda y: Fit(y, dy, hf, 2).run(F["simulation+HF, d=2"].p), "simulation+HF, d=3": lambda y: Fit(y, dy, hf, 3).run(F["simulation+HF, d=3"].p),
            "polynomial, degree 7": lambda y: Linear(y, cheb(7)), "spline, 8 intervals": lambda y: Linear(y, spline(8)), "spline, 16 intervals": lambda y: Linear(y, spline(16))}
    out["toys"] = {g: {f: [toys(rng, G, m, e, count) for e in (0.0, 0.02, 0.05, HISTORICAL)] for f, m in fits.items()} for g, G in gens.items()}
    (AUDIT / "development").mkdir(exist_ok=True)
    (AUDIT / "development/study.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    r = main(int(sys.argv[1]) if len(sys.argv) > 1 else 100)
    for cut in ("20_10", "25_15"):
        for k, v in r[cut].items():
            print(cut, f"{k:42s} chi2 {v['chi2']:8.0f}/{v['ndf']} p={v['p']:.1e} locked {100*v['locked'][0]:6.2f}±{100*v['locked'][1]:.2f}% free gain {v['free_gain']:.1f} geo {100*v['geometric_amplitude']:.1f}% gain {v['geometric_gain']:.1f} ret {v['retention']:.2f}")
    for l, v in r["files"].items():
        print(l, {k: (round(a["chi2"]), a["ndf"], round(100 * a["locked"][0], 2), round(100 * a["locked"][1], 2)) for k, a in v.items()})
    for g, v in r["toys"].items():
        for f, t in v.items():
            print(f"{g:24s}{f:24s}", " ".join(f"{100*a['injected']:.1f}->{100*a['mean']:.2f}±{100*a['spread']:.2f} (err {100*a['error']:.2f}) rate {a['rate_1pct']:.2f} |" for a in t))
