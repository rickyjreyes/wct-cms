"""The ring's own magnetic field: how it changes the level ratios of a neutral relativistic ring.

If the quanta of the confined wave carry charge e, the static ring carries I = e M/(2 pi n) and its field adds W = -(I^2/2) (4 pi)^-1 oint oint dl.dl'/|r - r'|
at fixed winding, to first order in alpha. The tension that keeps the radius stationary cancels the logarithm of the core size. What is left,
in units of the bending form, with x = I^2 R^2/(4 pi B) (Heaviside units):
  out of the plane  w^2 = (B/U R^4) [ p^2 (p^2 - 1) + x F_p ]
  in the plane      w^2 = (B/U R^4) p^2 [ (p^2 - 1)^2 + x G_p ] / (p^2 + 1)
  F_p = (2 p^2 - 3/2) S_p - p^2/2,  G_p = (2 p^2 - 1/2) S_p - p^2/2 - 1,  S_p = 1 + 1/3 + ... + 1/(2p - 1)
F_p is known from Protocol E. G_p was read off the second variation of the double integral for a displacement that keeps the length (second()), p = 1 to 5;
it is a numerical identification, not a proof. x follows from masses: x = alpha M^2 R/(4 pi n^2 E_b), and in the healthy theory x = alpha U^2 n^2/(q^4 B e_s^2).
Not computed: the field's share of the inertia, y = alpha M R/(2 pi n^2) = 2 x E_b/M. It enters as an error y on every log ratio (healthy theory: y = 0.34 x/n^2).
"""
import json
import sys

import numpy as np
from scipy.stats import chi2, norm

from finite_size import C, DC, SPAN

ALPHA = 1 / 137.036
S_P = lambda p: sum(1 / (2 * j - 1) for j in range(1, p + 1))
F = lambda p: (2 * p * p - 1.5) * S_P(p) - p * p / 2                  # closed form, Protocol E
G = lambda p: (2 * p * p - .5) * S_P(p) - p * p / 2 - 1


def second(p, plane, a=.02, N=6000, eps=1e-3):
    """Second variation of -(1/2)[L_geom - (dL_geom/dR / 2 pi) length] per pi eps^2 / R, core size a, R = 1."""
    t = 2 * np.pi * np.arange(N) / N

    def curve(e, R=1.):
        c, s = np.cos(t), np.sin(t)
        rad, tan, z = R + (e * np.cos(p * t) if plane else 0), (-e / p * np.sin(p * t) if plane else 0), (0 * t if plane else e * np.cos(p * t))
        r = np.array([rad * c - tan * s, rad * s + tan * c, z])
        k = np.fft.fftfreq(N, 1 / N)
        return r, np.fft.ifft(1j * k * np.fft.fft(r, axis=1), axis=1).real * 2 * np.pi / N

    def ind(r, d):
        out = 0.
        for m in range(0, N // 2 + 1, 1):
            q = ((r - np.roll(r, -m, 1)) ** 2).sum(0)
            w = 1 if m in (0, N // 2) else 2
            out += w * float(((d * np.roll(d, -m, 1)).sum(0) / np.sqrt(q + a * a)).sum())
        return out
    L = lambda d: float(np.sqrt((d ** 2).sum(0)).sum())
    r0, d0 = curve(0)
    rp, dp = curve(eps)
    rm, dm = curve(-eps)
    h = 1e-3
    slope = (ind(*curve(0, 1 + h)) - ind(*curve(0, 1 - h))) / (2 * h) / (2 * np.pi)
    d2 = (ind(rp, dp) + ind(rm, dm) - 2 * ind(r0, d0)) / 2 / eps ** 2
    l2 = (L(dp) + L(dm) - 2 * L(d0)) / 2 / eps ** 2
    return -(d2 - slope * l2) / np.pi




def squares(x):
    """omega^2 U R^4 / B of the four levels."""
    return {"2+": .8 * (9 + x * G(2)), "2-": 12 + x * F(2), "3-": .9 * (64 + x * G(3)), "3+": 72 + x * F(3)}


def log_ratios(x):
    w = squares(np.asarray(x, float))
    return np.stack([.5 * np.log(w[k] / w["2+"]) for k in ("2-", "3-", "3+")], -1)


def relation(sd, x=None, dx=0., nmin=10, count=100000, seed=0):
    """Chance that three unrelated levels fit the law with free winding number and either free x (0 to 30) or x known to a relative error dx."""
    u = 1 / nmin ** 2 * np.linspace(0, 1, 9)
    xs = np.r_[0, np.geomspace(.01, 30, 90)] if x is None else x * (1 + dx * np.linspace(-1.5, 1.5, 13 if dx else 1))
    X, V = [m.ravel() for m in np.meshgrid(xs, u, indexing="ij")]
    c = log_ratios(X) + np.outer(V, C)
    var = np.asarray(sd) ** 2 + np.outer(V, DC) ** 2 + (5 * V[:, None] ** 2) ** 2 + (.34 * X * V)[:, None] ** 2
    pull = 0 if x is None or not dx else ((X / x - 1) / dx) ** 2
    T = chi2.median(3 - (x is None) - 1)
    lo, hi = (c - 5 * var ** .5).min(0), (c + 5 * var ** .5).max(0)
    y = np.random.default_rng(seed).uniform(lo, hi, (count, 3))
    best = np.full(count, np.inf)
    for i in range(len(c)):
        k = ((y - c[i]) ** 2 / var[i]).sum(1) + (pull[i] if np.ndim(pull) else 0)
        best = np.minimum(best, k)
    p = 6 * np.prod(hi - lo) / SPAN ** 3 * np.mean(best < T)
    return float(p), float(norm.isf(p))


def main(scales, boxes, out):
    r = dict(coefficients={}, healthy=[], ratios=[], relation=[])
    for p in range(1, 6):
        f = lambda plane: [second(p, plane, a, N) for a, N in ((.04, 1500), (.02, 3000))]
        o, i = f(False), f(True)
        r["coefficients"][p] = dict(F=F(p), F_direct=o, G=G(p), G_direct=i)
    for s in json.load(open(scales)):
        r["healthy"].append(dict(s=s["s"], m2=s["m2"], x_times_es2_over_n2=ALPHA * s["E"] ** 2 / (s["q"] ** 4 * s["B"]), inertia_share_times_es2=ALPHA * s["quanta_per_turn"] / (2 * np.pi)))
    for x in (0, .01, .03, .1, .3, 1, 3, 10, 30, 1e6):
        r["ratios"].append(dict(x=x, **{k: float(v) for k, v in zip(("2-", "3-", "3+"), np.exp(log_ratios(x)))}))
    for e in json.load(open(boxes))["errors"]:
        if e["B"] == 100. and e["eta"] == .1 and e["photons_per_level"] >= 100:
            sd = e["sd_log_ratios"]
            r["relation"].append(dict(photons_per_level=e["photons_per_level"], x_free=relation(sd), x_1_known_5_percent=relation(sd, 1., .05), x_zero=relation(sd, 0.)))
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:4])
    for p, c in r["coefficients"].items():
        print(p, {k: np.round(v, 4).tolist() for k, v in c.items()})
    for k in ("healthy", "ratios", "relation"):
        for x in r[k]:
            print(x)
