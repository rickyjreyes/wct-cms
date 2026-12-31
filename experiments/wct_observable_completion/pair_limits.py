"""Protocol F, item F2: upper limits on soft muon or electron pairs from ring levels, CMS SUS-18-004 (arXiv:2111.06296, Table 4, 137 fb^-1).

NOT BLIND. The observed column was seen while the table layout was being read, before the protocol was frozen. Limits only; no significance may be quoted.
Counts with missing momentum above 200 GeV, summed; background errors added linearly over the missing-momentum bins, independent between mass bins.
Efficiency is taken as constant over 1-50 GeV in pair mass, so the limits are on pairs that pass the selection, not on a cross-section.
"""
import json
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

from pair_endpoints import RATIO, density

EDGE = np.array([1., 4., 10., 20., 30., 50.])
B = np.array([[5.5, 17.8, 60.1, 44.3, 27.7], [2.7, 7.7, 23.8, 17.0, 11.6], [1.5, 5.2, 13.5, 8.8, 6.8]])
SB = np.array([[2.5, 4.4, 8.3, 7.1, 5.6], [1.9, 3.9, 5.4, 4.5, 5.8], [1.3, 2.5, 4.1, 3.2, 3.0]])
OBS = np.array([[2, 19, 59, 47, 24], [2, 11, 19, 13, 10], [1, 3, 15, 13, 9]])


def nll(s, n, b, sb):
    """Poisson x Gaussian with the background profiled exactly: theta solves a quadratic."""
    # d/dB: 1 - n/(s+B) + (B-b)/sb^2 = 0
    v = sb ** 2
    p, q = s - b + v, -s * b + v * s - v * n
    x = np.maximum((-p + np.sqrt(np.maximum(p * p - 4 * q, 0))) / 2, 1e-9)
    m = np.maximum(s + x, 1e-12)
    return float(np.sum(m - n * np.log(m) + (x - b) ** 2 / (2 * v)))


def limit(t, n, b, sb):
    """95% CLs upper limit on the yield with the asymptotic q-tilde statistic; also the expected one."""
    f = lambda y, n: nll(y * t, n, b, sb)

    def best(n):
        y = np.linspace(0, 300, 1201)
        v = [f(a, n) for a in y]
        return y[int(np.argmin(v))], min(v)

    def cls(y, n):
        yb, fb = best(n)
        q = max(2 * (f(y, n) - fb), 0) if y >= yb else 0
        qa = max(2 * (f(y, b) - best(b)[1]), 1e-12)
        return norm.sf(q ** .5) / norm.cdf(qa ** .5 - q ** .5)
    return tuple(brentq(lambda y: cls(y, k) - .05, .5, 280) for k in (n, b))


def main(out):
    b, sb, n = B.sum(0), SB.sum(0), OBS.sum(0)
    rows = []
    for name in ("2+", "2-", "3-", "3+"):
        for E in (3., 5., 8., 12., 18., 25., 40.):                    # end point of this level
            t = density(name, E, EDGE)
            if t.sum() < .05:
                continue
            o, x = limit(t, n, b, sb)
            rows.append(dict(level=name, end_point=E, in_window=float(t.sum()), limit_pairs=o, expected=x, limit_fb=o / 137.))
    r = dict(blind=False, note="limits only; the observed counts were seen before the freeze", background=b.tolist(), background_error=sb.tolist(), observed=n.tolist(), rows=rows)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    main(sys.argv[1])
