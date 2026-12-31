"""Can a discovery be told apart? (a) spin and rate of a stable charged particle, (b) the coefficient-free level relations against unrelated levels.

(a) spin 0: (3/4) sin^2; spin 1/2 from one photon: (1 + b^2 c^2 + 1 - b^2)/N. Events for a median 3 sigma preference from 2 N KL = 9, inside |cos| < 0.9.
    Rate: spin 1/2 over spin 0 at equal mass and charge is 2 (3 - b^2)/b^2, never below 4.
(b) residuals r+ and r- of Protocol G. Alternatives: four unrelated levels, 3 waves log-uniform within a factor 1.5 to 6 above the lowest, 2- within 1 to 2 times it.
    A ring's own residuals: finite-size offset a/n^2, known to 30%, plus the energy resolution d (relative, per level).
"""
import json
import sys

import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2, norm


def spin(beta, cut=.9):
    f0 = lambda c: 1 - c * c
    f1 = lambda c: 1 + beta ** 2 * c * c + 1 - beta ** 2
    n0, n1 = quad(f0, -cut, cut)[0], quad(f1, -cut, cut)[0]
    kl = quad(lambda c: f0(c) / n0 * np.log(f0(c) / n0 / (f1(c) / n1)), -cut, cut)[0]
    return dict(beta=beta, events_3_sigma=9 / 2 / kl, rate_ratio=2 * (3 - beta ** 2) / beta ** 2)


def residuals(m2, p2, m3, p3):
    """Levels squared: 2-, 2+, 3-, 3+."""
    return np.stack([1 - (13.2 * m2 - 12 * p2) / p3, 1 - (9.6 * m2 - 8 * p2) / m3])


def power(d, n, da, x=0., count=200000, seed=1):
    """Chance that unrelated levels fit the two relations as well as a typical true ring does (its known offset a/n^2 taken out, 30% of it kept as error)."""
    rng = np.random.default_rng(seed)
    true = np.array([12 + 20 / 3 * x, 7.2 + 5.6 * x, 57.6 + 19.2 * x, 72 + 20.8 * x])
    g = true[:, None] * np.exp(2 * d * rng.normal(size=(4, count)))
    r = residuals(*g)
    c = np.cov(r) + np.diag(np.asarray(da) ** 2 / n ** 4)
    inv = np.linalg.inv(c)
    p2 = np.ones(count)
    alt = np.stack([np.exp(rng.uniform(0, 2 * np.log(2), count)), p2, np.exp(rng.uniform(2 * np.log(1.5), 2 * np.log(6), count)), np.exp(rng.uniform(2 * np.log(1.5), 2 * np.log(6), count))])
    q = residuals(*alt)
    T = np.einsum("ik,ij,jk->k", q, inv, q)
    p = float((T < chi2.median(2)).mean())
    return dict(resolution=d, n=n, x=x, chance=max(p, 1 / count), sigma=float(norm.isf(max(p, 1 / count))), widths=np.sqrt(np.diag(c)).tolist())


def main(out, scan):
    g2 = json.load(open(scan))["G2"]
    a = [g2["x=0 r+"]["values"][0] * 100, g2["x=0 r-"]["values"][0] * 100]
    rows = [power(d, n, [abs(v) * .3 for v in a], x) for x in (0., 1.) for n in (6, 10) for d in (.001, .003, .01, .03)]
    r = dict(spin=[spin(b) for b in (.3, .6, .9, .99)], finite_size=a, relations=rows)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=0)[:3000])
