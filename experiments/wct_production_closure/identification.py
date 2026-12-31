"""How strongly four lines can identify a ring, with one stated statistical model. Replaces the products of residual probabilities of the first draft.

Data: ln E^2 of the lines, Gaussian, covariance = photon statistics + energy scale common to all lines + nonlinearity (a slope in ln E) + finite ring size.
Ring hypothesis: E_j^2 = U (a_j + b_j x)(1 + c_j/n^2), U > 0 and x >= 0 free. The common scale is absorbed by U, so it costs nothing.
Statistic T: chi^2 of the best (U, x). True rings give a median T of T50; the chance is P(T < T50) when the lines have nothing to do with each other.
Look-elsewhere: with N lines seen, every ordered choice of four is tried, and the smallest T counts.
Combination of independent rings: Fisher, -2 sum ln p against chi^2 with 2k degrees of freedom. Multiplying p-values is not a p-value.
The chance depends on how 'unrelated' lines are drawn; three priors are shown. No prior is derived from anything, so none of these numbers is a discovery significance.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"
a_ = np.array([7.2, 12., 57.6, 72.])                                   # 2+, 2-, 3-, 3+ in rising order for every x
b_ = np.array([5.6, 20 / 3, 19.2, 20.8])
T_ = np.linspace(0, 1, 101)                                            # x = t/(1 - t)
CURVE = np.log(a_ * (1 - T_[:, None]) + b_ * T_[:, None])              # 101 x 4


def covariance(stat, slope, n, size):
    """Of ln E^2. stat: relative error per line; slope: error of d ln E(measured)/d ln E; size: finite-size errors times n^2 of ln E^2(3-), ln E^2(3+)."""
    l = CURVE[50] / 2
    v = 2 * slope * (l - l.mean())
    return np.diag((2 * stat) ** 2 + np.array([1e-12, 1e-12, (size[0] / n ** 2) ** 2, (size[1] / n ** 2) ** 2])) + np.outer(v, v)


class Test:
    def __init__(self, C):
        W = np.linalg.cholesky(np.linalg.inv(C)).T
        o = W @ np.ones(4)
        P = np.eye(4) - np.outer(o, o) / (o @ o)                       # takes the common scale out
        u, s, _ = np.linalg.svd(P)
        self.M = u[:, :3].T @ W
        self.c = CURVE @ self.M.T
        self.C = C

    def T(self, y):
        """y: (..., 4) of ln E^2 in rising order. Distance to the curve, straight between its points."""
        z = y @ self.M.T
        d0, d1 = self.c[:-1], np.diff(self.c, axis=0)
        best = np.full(z.shape[:-1], np.inf)
        for p, d in zip(d0, d1):
            w = z - p
            t = np.clip(w @ d / (d @ d), 0, 1)
            best = np.minimum(best, ((w - t[..., None] * d) ** 2).sum(-1))
        return best

    def median(self, rng, x=1., count=20000):
        y = np.log(a_ + b_ * x) + rng.multivariate_normal(np.zeros(4), self.C, count)
        return float(np.median(self.T(np.sort(y, -1))))


def unrelated(rng, count, N, prior):
    """ln E^2 of N lines, sorted. Range: a factor 6 in energy (rings span 2.4 to 3.2)."""
    if prior == "log-uniform":
        y = rng.uniform(0, 2 * np.log(6), (count, N))
    elif prior == "uniform":
        y = 2 * np.log(rng.uniform(1, 6, (count, N)))
    else:                                                              # doublets: pairs of near lines, as in split multiplets, the prior most like a ring
        c = rng.uniform(0, 2 * np.log(6), (count, (N + 1) // 2))
        g = np.abs(rng.normal(0, .5, c.shape))
        y = np.concatenate([c, c + g], 1)[:, :N]
    return np.sort(y, 1)


def chance(test, T50, rng, N, prior, count):
    y = unrelated(rng, count, N, prior)
    best = np.full(count, np.inf)
    for q in itertools.combinations(range(N), 4):
        best = np.minimum(best, test.T(y[:, q]))
    k = int((best < T50).sum())
    return dict(p=k / count, error=max(k, 1) ** .5 / count)


def alternatives():
    """Lines of other bound systems, lowest twelve. The best choice of four (any order-preserving one) is quoted as the residual closest to a ring, in ln E^2."""
    k = np.arange(1, 13.)
    lists = {
        "equal spacing (oscillator)": k,
        "rigid rotor, energies": k * (k + 1),
        "rigid rotor, lines": 2 * k,
        "liquid drop": np.sqrt((k + 1) * k * (k + 3)),
        "Coulomb series": 1 - 1 / (k + 1) ** 2,
        "loop held by tension, out of plane": 2 * (k + 1),
        "string (Regge), E^2 linear": np.sqrt(k),
        "membrane": np.array([2.4048, 3.8317, 5.1356, 5.5201, 6.3802, 7.0156, 7.5883, 8.4172, 8.6537, 8.7715, 9.7610, 9.9361]),
    }
    unit = Test(np.eye(4) * 1.)
    out = {}
    for name, e in lists.items():
        y = 2 * np.log(np.sort(e))
        first = float(unit.T(y[None, :4])[0]) ** .5
        best = min((float(unit.T(y[None, list(q)])[0]) ** .5, q) for q in itertools.combinations(range(len(e)), 4))
        out[name] = dict(lowest_four=first / 2, best_of_495=best[0] / 2, lines=[int(i) + 1 for i in best[1]])      # as a relative energy misfit
    return out


def boost(rng, eta, rows=400000):
    """Photons from a ring moving with rapidity eta, emission symmetric about 90 degrees: the mean of ln E weighted with 1/E is exactly ln E0; spread per photon."""
    c = rng.uniform(-1, 1, rows)
    l = np.log(np.cosh(eta) + np.sinh(eta) * c)
    w = np.exp(-l)
    m = (w * l).sum() / w.sum()
    return dict(eta=eta, bias=float(m), bias_error=float(np.sqrt((w ** 2 * (l - m) ** 2).sum()) / w.sum()), spread=float(np.sqrt((w ** 2 * (l - m) ** 2).sum() / rows) / w.mean()))


def photons_needed(spread, det, target, bg):
    """Photons per line for a relative error 'target'; bg = background under the line over signal."""
    return (spread ** 2 + det ** 2) * (1 + bg) / target ** 2


def main(out, count=200000):
    rng = np.random.default_rng(20261231)
    rel = json.loads((A / "verdicts/refined.json").read_text())["table"]
    size = [.3 * max(abs(rel[f"n={n} x=0"][k]) * n * n for n in (10, 14, 20)) for k in ("r-", "r+")]      # offset known to 30 percent
    rows = []
    for n in (6, 10, 20):
        for stat in (.001, .003, .01, .03):
            t = Test(covariance(stat, .003, n, size))
            T50 = t.median(rng)
            r = dict(n=n, resolution=stat, T50=T50)
            for prior in ("log-uniform", "uniform", "doublets"):
                r[prior] = {str(N): chance(t, T50, rng, N, prior, count if N == 4 else count // 10) for N in ((4, 6, 8) if n == 10 and stat in (.003, .01) else (4,))}
            rows.append(r)
    one = next(r for r in rows if r["n"] == 10 and r["resolution"] == .01)["log-uniform"]["4"]["p"]
    two = next(r for r in rows if r["n"] == 6 and r["resolution"] == .01)["log-uniform"]["4"]["p"]
    fisher = float(chi2.sf(-2 * np.log(one * two), 4))
    need = {k: float(np.exp(-chi2.isf(2.867e-7, 2 * k) / 2 / k)) for k in (1, 2, 3, 4, 6)}
    b = [boost(rng, e) for e in (.1, .3, .6, 1.)]
    ph = {f"rapidity {v['eta']}": {f"{t:g}": photons_needed(v["spread"], .015, t, 1.) for t in (.003, .01, .03)} for v in b}
    r = dict(size_errors=size, rows=rows, pair=dict(p=[two, one], product=one * two, fisher=fisher, fisher_sigma=float(norm.isf(fisher))), chance_per_ring_needed_for_5_sigma=need, alternatives=alternatives(), boost=b, photons_per_line=ph)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:2])
    for v in r["rows"]:
        print(v["n"], v["resolution"], "T50 %.2f" % v["T50"], {p: {k: "%.1e" % w["p"] for k, w in v[p].items()} for p in ("log-uniform", "uniform", "doublets")})
    for k in ("pair", "chance_per_ring_needed_for_5_sigma", "alternatives", "boost", "photons_per_line"):
        print(k, json.dumps(r[k], indent=0) if k == "alternatives" else r[k])
