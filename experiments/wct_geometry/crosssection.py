"""Published CMS d sigma/dm (arXiv:1812.10529) against the simulated Drell-Yan spectrum of *dressed* leptons (dR < 0.1).

ln sigma_i = ln T_i(f) + P_d(ln m_i) + waves;   T = f sigma10 dy10 + sigma50 dy50;   ln f = 0 +- 0.2 is a nuisance (normalization of the
10-50 GeV sample relative to the sample above 50 GeV).  Errors: published total error per bin, uncorrelated, plus digit rounding.
python crosssection.py PAPER.txt CHANNEL       CHANNEL: mu (Table 3) or e (Table 4)
"""
from __future__ import annotations

import re
import sys

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.stats import chi2

from constrained import XSEC
from spectra import OMEGA, PHASE, ROOT
from unfolded import NUMBER

TABLE = {"mu": ("Table 3: Summary of the measured values", "Table 4: Summary of the measured values"), "e": ("Table 4: Summary of the measured values", "Table 5: Summary of the measured values")}
PRIOR = 0.2
TRUTH = ROOT / "audit/2026-12-26-geometry/histograms/dressed.npz"


def table(text, channel):
    a, b = (text.index(t) for t in TABLE[channel])
    rows = []
    for line in text[a:b].split("\n"):
        m, v = re.match(r"\s*(\d+)–(\d+)\s", line), re.findall(NUMBER, line)
        if m and len(v) == 5:
            rows.append([float(m[1]), float(m[2])] + [float(x) * 10.0 ** (int(y.replace("−", "-")) if y else 1) for x, y in v])
    return np.array(rows)


class Theory:
    def __init__(self, channel, kind="dressed"):
        with np.load(TRUTH) as z:
            self.E = z["edges"]
            self.h = [z[f"{s}_{channel}_{kind}"] * XSEC[s] / float(z["n" + s[2:]]) for s in ("dy10", "dy50")]
            self.v = [z[f"{s}_{channel}_{kind}"] * (XSEC[s] / float(z["n" + s[2:]])) ** 2 for s in ("dy10", "dy50")]
        self.m = np.sqrt(self.E[1:] * self.E[:-1])

    def bins(self, h, lo, hi):
        C = np.r_[0, np.cumsum(h)]
        return np.interp(np.log(hi), np.log(self.E), C) - np.interp(np.log(lo), np.log(self.E), C)

    def __call__(self, lo, hi, f=1.0, w=1.0):
        a, b = (self.bins(h * w, lo, hi) / (hi - lo) for h in self.h)
        e = np.sqrt(f * f * self.bins(self.v[0], lo, hi) + self.bins(self.v[1], lo, hi)) / (hi - lo)
        return f * a + b, f * a / (f * a + b), e / (f * a + b)


def select(lo, hi, z=False):
    return (lo >= 15) & (hi <= 120) & (z | (hi <= 80) | (lo >= 100))


def analyse(lo, hi, value, rel, degree, channel, k=OMEGA, phase=PHASE, kind="dressed", prior=PRIOR, z=False):
    use = select(lo, hi, z)
    lo, hi, value, rel = lo[use], hi[use], value[use], rel[use]
    T = Theory(channel, kind)
    x = np.log(np.sqrt(lo * hi))
    P = chebvander(2 * (x - x[0]) / (x[-1] - x[0]) - 1, degree)
    f = 1.0
    for _ in range(20):  # the nuisance enters through its derivative, iterated to convergence
        t, share, et = T(lo, hi, f)
        waves = np.array([T(lo, hi, f, g)[0] / t for g in (np.cos(k * np.log(T.m) - phase), np.sin(k * np.log(T.m) - phase))]).T
        s = np.hypot(rel, et)
        y = np.r_[np.log(value / t) / s, -np.log(f) / prior]
        res = {}
        for name, G in (("none", waves[:, :0]), ("locked", waves[:, :1]), ("free", waves)):
            A = np.r_[np.c_[share, P, G] / s[:, None], np.eye(1, 2 + degree + G.shape[1]) / prior]
            C = np.linalg.inv(A.T @ A)
            b = C @ A.T @ y
            res[name] = (b, np.sqrt(np.diag(C)), float(np.sum((y - A @ b) ** 2)))
        step = res["none"][0][0]
        if abs(step) < 1e-6:
            break
        f *= np.exp(step)
    c = res["none"][2]
    ndf = len(x) - degree - 1
    b, e, q = res["locked"]
    out = dict(degree=degree, bins=len(x), chi2=c, ndf=ndf, p=float(chi2.sf(c, ndf)), ratio=float(f), ratio_error=float(res["none"][1][0]), locked=float(b[-1]), locked_error=float(e[-1]), locked_gain=c - q)
    b, e, q = res["free"]
    return out | dict(free=b[-2:].tolist(), free_error=e[-2:].tolist(), free_gain=c - q)


def measured(path, channel):
    t = table(open(path, encoding="utf-8").read(), channel)
    lo, hi, v, tot = t[:, 0], t[:, 1], t[:, 2], t[:, 6]
    return lo, hi, v, np.hypot(tot / v, 0.1 / np.sqrt(12) / (v / 10 ** np.floor(np.log10(v) + 1e-9)))


def run(path, channel, **kw):
    lo, hi, v, rel = measured(path, channel)
    return dict(channel=channel, rows=len(lo), median_relative_error=float(np.median(rel[select(lo, hi)])), fits=[analyse(lo, hi, v, rel, d, channel, **kw) for d in (1, 2, 3)])


if __name__ == "__main__":
    import json
    print(json.dumps(run(*sys.argv[1:3]), indent=1))
