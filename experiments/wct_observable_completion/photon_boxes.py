"""Photons from ring levels made in e+ e- -> X* X-bar at fixed energy: boxes whose edges give the level energies.

In the rest frame of X* the photon energy is e0 = E (1 - E/2M). X* moves with rapidity eta, the same for all levels up to E/M, and the decay of an
unpolarised state is isotropic, so dN/dw is flat between e0 exp(-eta) and e0 exp(eta). The product of the two edges is e0^2 for any speed.
Prediction: box centres at E (1, sqrt(5/3), 2 sqrt 2, sqrt 10), one common width 2 eta. Free: E, eta, four yields.
Background: flat in ln w, B events per unit ln w. Resolution 2%. Both are reference values, not a detector simulation.

relation(sd)  chance that unrelated levels match the three ratios as well as the true ones do: this, not the size of the excess, tests the theory.
"""
import json
import sys

import numpy as np
from scipy.stats import chi2, norm

from pair_endpoints import RATIO, THEORY, Fit

NAMES = ("2+", "2-", "3-", "3+")
EDGE = np.geomspace(.2, 8., 370)                                      # in units of E; 1% bins
RES = .02


def box(c, eta, e=EDGE, res=RES):
    """Smeared box, normalised, integrated over the bins of e."""
    a, b = np.log(c) - eta, np.log(c) + eta
    u = np.linspace(a - 6 * res, b + 6 * res, 1600)
    f = np.where((u >= a) & (u <= b), np.exp(u), 0)
    k = np.arange(-240, 241) * (u[1] - u[0])
    k = k[abs(k) < 6 * res]
    w = np.exp(-.5 * (k / res) ** 2)
    f = np.convolve(f, w / w.sum(), "same")
    c_ = np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2)]
    return np.diff(np.interp(np.log(e), u, c_ / c_[-1]))


def flat(B, e=EDGE):
    return B * np.diff(np.log(e))


def errors(N, B, eta, levels=4, width=.1):
    """Standard errors of the log centres (free centres, common eta) for N photons per level, and of the ratios to the first."""
    b, d = flat(B), 1e-3
    names = NAMES[:levels]
    c = np.array([RATIO[n] for n in names])
    rows = [box(x, eta) for x in c]
    m = b + N * np.sum(rows, 0)
    rows += [N * (box(x * np.exp(d), eta) - box(x * np.exp(-d), eta)) / (2 * d) for x in c]
    rows.append(N * sum(box(x, eta + d) - box(x, eta - d) for x in c) / (2 * d))
    t = np.linspace(-1, 1, len(b))
    rows += [b, b * t, b * t * t]
    A = np.array(rows)
    F = (A / m) @ A.T
    F[-3:, -3:] += np.eye(3) / width ** 2
    C = np.linalg.inv(F)
    k = levels
    return [float((C[k + j, k + j] + C[k, k] - 2 * C[k, k + j]) ** .5) for j in range(1, k)], float(C[k, k] ** .5), float(C[2 * k, 2 * k] ** .5)


def relation(sd, span=np.log(10.), T=None):
    """Probability that three levels placed at random (uniform in ln, any order) fit the predicted ratios with chi2 <= T; T = median by default."""
    T = chi2.median(3) if T is None else T
    return float(6 * 4 * np.pi / 3 * T ** 1.5 * np.prod(sd) / span ** 3)


def total(sd):
    return [float(np.hypot(s, THEORY[n])) for s, n in zip(sd, NAMES[1:])]


def needed(z, names, B, eta, truth=None):
    """Photons per level for an expected local significance z of the last named level on top of the others."""
    b, fit = flat(B), Fit(flat(B))
    S = np.array([box(RATIO[n], eta) for n in names])
    lo, hi = 0., 1e5
    for _ in range(40):
        y = (lo + hi) / 2
        n = b + y * S.sum(0)
        q = 2 * (fit.nll(n, S[:-1])[0] - fit.nll(n, S)[0])
        lo, hi = (y, hi) if q < z * z else (lo, y)
    return hi


def rival(N, B, eta, r):
    """Expected 2 ln L between the true first two levels and a rival ratio r, after refitting energy, common width and yields."""
    b, fit = flat(B), Fit(flat(B))
    n = b + N * (box(1., eta) + box(RATIO["2-"], eta))
    true = fit.nll(n, np.array([box(1., eta), box(RATIO["2-"], eta)]))[0]
    best = np.inf
    for x in np.geomspace(.6, 1.6, 41):
        for h in eta * np.array([.6, .8, 1., 1.2, 1.5, 2.]):
            best = min(best, fit.nll(n, np.array([box(x, h), box(x * r, h)]))[0])
    return 2 * (best - true)


def toys(seed, N, B, eta, count):
    """Injection and recovery of the first ratio with free width: bias and coverage."""
    rng, b, fit = np.random.default_rng(seed), flat(B), Fit(flat(B))
    r0 = np.log(RATIO["2-"])
    e, h, r = np.linspace(-.06, .06, 13), eta + np.linspace(-.06, .06, 13), r0 + np.linspace(-.12, .12, 25)
    one = {(i, j): box(np.exp(x), y) for i, x in enumerate(e) for j, y in enumerate(h)}
    two = {(i, k, j): box(np.exp(x + z), y) for i, x in enumerate(e) for k, z in enumerate(r) for j, y in enumerate(h)}
    m = b + N * (box(1., eta) + box(RATIO["2-"], eta))
    out = dict(N=N, B=B, eta=eta, best=[], in68=0, in95=0, count=count)
    for _ in range(count):
        n = rng.poisson(m)
        # coordinate search over (e, h) for every ratio, started from the truth
        prof, i, j = [], 6, 6
        for k in range(len(r)):
            best, (a, c) = np.inf, (i, j)
            seen = {}
            while True:
                near = [(a + p, c + q) for p in (-1, 0, 1) for q in (-1, 0, 1) if 0 <= a + p < len(e) and 0 <= c + q < len(h)]
                for s in near:
                    if s not in seen:
                        seen[s] = fit.nll(n, np.array([one[s], two[s[0], k, s[1]]]))[0]
                s = min(near, key=seen.get)
                if seen[s] >= best - 1e-12:
                    break
                best, (a, c) = seen[s], s
            prof.append(best)
        prof = np.array(prof)
        k = int(prof.argmin())
        out["best"].append(float(r[k] - r0))
        out["in68"] += int(2 * (prof[12] - prof[k]) < 1)
        out["in95"] += int(2 * (prof[12] - prof[k]) < 3.841)
    return out


def main(out):
    r = dict(resolution=RES, errors=[], existence=[], second=[], rivals=[], relation=[])
    for eta in (.1, .3, .6):
        for B in (10., 100., 1000.):
            r["existence"].append(dict(eta=eta, B=B, photons={str(z): needed(z, ("2+",), B, eta) for z in (3, 4, 5, 6)}))
            r["second"].append(dict(eta=eta, B=B, photons_per_level={str(z): needed(z, ("2+", "2-"), B, eta) for z in (3, 4, 5, 6)}))
            for N in (30, 100, 300, 1000, 3000):
                sd, sE, sh = errors(N, B, eta)
                p = relation(total(sd))
                r["errors"].append(dict(eta=eta, B=B, photons_per_level=N, sd_log_ratios=sd, sd_log_E=sE, sd_eta=sh, relation_p=p, relation_z=float(norm.isf(min(p, .5))),
                                        relation_z_without_theory_error=float(norm.isf(min(relation(sd), .5)))))
    for eta in (.1, .3):
        for N in (30, 100):
            r["rivals"].append(dict(eta=eta, B=100., photons_per_level=N, two_lnL={str(x): rival(N, 100., eta, x) for x in (1.5, 1.658, 1.936, 2.0)}))
    cap = relation([THEORY[n] for n in NAMES[1:]])
    r["relation"] = dict(theory_error=THEORY, best_possible_p=cap, best_possible_z=float(norm.isf(cap)),
                         equal_error_needed={str(z): float((norm.sf(z) / relation([1, 1, 1])) ** (1 / 3)) for z in (3, 4, 5, 6)})
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    if sys.argv[1] == "toys":
        json.dump(toys(int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])), open(sys.argv[2], "w"))
    else:
        r = main(sys.argv[1])
        for k in ("errors", "existence", "second", "rivals"):
            for x in r[k]:
                print(k, {a: (np.round(b, 4).tolist() if isinstance(b, (list, float)) else ({c: round(d, 1) for c, d in b.items()} if isinstance(b, dict) else b)) for a, b in x.items()})
        print(r["relation"])
