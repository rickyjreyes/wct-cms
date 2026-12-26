"""Protocol C, stage 1: geometries beyond the circle.  No CMS spectrum is read here.  python general.py OUT.json

orbits      quark orbits quantized by Bohr-Sommerfeld with L = hbar/2 (Langer, S states) in the Cornell, Martin and logarithmic
            potentials: rosettes with strongly varying curvature, no fitted number; H_gamma on one radial period, tau = 0
similarity  k of two loops of equal shape depends only on their size ratio (all weights, modes, torsion)
collective  exact normal-mode spectra of loops, tubes and cavities; first pair = the two lowest nonzero levels
sqrt6       prevalence of a ratio sqrt(6), and its occurrence on continuous families
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spherical_jn

from geometry import HBARC, ellipse, frequency, sample_curve, spectrum, torus_curve  # noqa: F401
from quarkonium import PDG, POTENTIALS, STATES
from spectra import OMEGA

WEIGHTS = {"equal": (2 / 3, 2 / 3), "tangent": (1.0, 0.0), "normal": (1.0, 1.0), "transverse": (0.5, 1.0)}  # factors of kappa^2, tau^2
ROOT6 = float(np.sqrt(6))


# ---------------------------------------------------------------- orbits
def orbit(V, mq, nr, L=0.5, n=4096):
    """One radial period (turning point to turning point and back) on equal arc length: energy, length, kappa(s), dwell weights"""
    mu = mq / 2
    dV = lambda r: (V(r * (1 + 1e-6)) - V(r * (1 - 1e-6))) / (2e-6 * r)
    p2 = lambda E, r: 2 * mu * (E - V(r)) - (L / r) ** 2
    r0 = brentq(lambda r: dV(r) - L * L / (mu * r**3), 1e-4, 100)
    floor = V(r0) + L * L / (2 * mu * r0 * r0)

    def turning(E):
        return brentq(lambda r: p2(E, r), 1e-6, r0), brentq(lambda r: p2(E, r), r0, 1e4 if p2(E, 1e4) < 0 else 1e9)

    def action(E):
        a, b = turning(E)
        c, d = (a + b) / 2, (b - a) / 2
        return 2 * quad(lambda t: np.sqrt(max(p2(E, c - d * np.cos(t)), 0)) * d * np.sin(t), 0, np.pi, limit=200)[0] - 2 * np.pi * (nr + 0.5)
    step = 0.05
    top = floor + step
    while action(top) < 0:
        step = step if p2(top + step, 1e9) < 0 else step / 2  # stay below an ionization threshold
        top += step
    E = brentq(action, floor + 1e-9, top, xtol=1e-12)
    a, b = turning(E)
    c, d = (a + b) / 2, (b - a) / 2
    t = (np.arange(200000) + 0.5) * np.pi / 200000
    r = c - d * np.cos(t)
    dr = d * np.sin(t) * np.pi / 200000
    vr = np.sqrt(np.maximum(p2(E, r), 1e-30)) / mu
    v = np.sqrt(2 * (E - V(r)) / mu)
    time = dr / vr
    s = np.cumsum(time * v)
    kappa = L * dV(r) / (mu**2 * r * v**3)
    half = np.interp((np.arange(n // 2) + 0.5) * s[-1] / (n // 2), s, kappa)
    return dict(E=E, length=2 * s[-1], kappa=np.r_[half, half[::-1]], turning=(a, b), dwell=float(np.sum(kappa**2 * time) / time.sum()), radius=float(np.sum(r * time) / time.sum()))


def orbits():
    out = {}
    for name, (V, mc, mb) in POTENTIALS.items():
        rows = {}
        for state, flavour, nr in STATES:
            m = {"c": mc, "b": mb}[flavour]
            o = orbit(V, m, nr)
            q = dict(mass=2 * m + o["E"], pdg=PDG[state], mean_radius_fm=o["radius"] * HBARC, turning_fm=[x * HBARC for x in o["turning"]], curvature_max_over_min=float(o["kappa"].max() / o["kappa"].min()))
            for w, (a, _) in WEIGHTS.items():
                q[w + "_eigenvalue"] = float(np.sqrt(spectrum(o["length"], a * o["kappa"] ** 2, 2)[0]))
                q[w + "_dwell"] = float(np.sqrt(a * o["dwell"]))
            rows[state] = q
        kinds = [f"{w}_{k}" for w in WEIGHTS for k in ("eigenvalue", "dwell")]
        names = [s[0] for s in STATES]
        out[name] = dict(states=rows, pairs={k: {f"{a} | {b}": 2 * np.pi / abs(np.log(rows[b][k] / rows[a][k])) for i, a in enumerate(names) for b in names[i + 1:]} for k in kinds},
                         collective={k: collective_peak([rows[s][k] for s in names]) for k in kinds})
    return out


def collective_peak(E, lo=2.0, hi=20.0):
    """Highest maximum of the power of equally weighted levels (Eq. 45 of the manuscript)"""
    k = np.arange(lo, hi, 0.001)
    P = np.abs(np.exp(1j * np.outer(k, np.log(E))).sum(1)) ** 2
    i = 1 + np.flatnonzero((P[1:-1] > P[:-2]) & (P[1:-1] >= P[2:]))
    return float(k[i[np.argmax(P[i])]]) if len(i) else None


# ---------------------------------------------------------------- similarity
def similarity(ratio=2.2):
    """k between a curve and its copy enlarged by `ratio`, for planar and knotted loops, all weights and three modes: always 2 pi/ln(ratio)"""
    out = []
    for f in (ellipse(0.5), ellipse(0.9), torus_curve(2, 3, 0.25), torus_curve(3, 4, 0.25)):
        _, L, kappa, tau = sample_curve(f)
        for a, b in WEIGHTS.values():
            W = a * kappa**2 + b * tau**2
            l1, l2 = spectrum(L, W, 3), spectrum(ratio * L, W / ratio**2, 3)
            out += [frequency(x, y) for x, y in zip(l1, l2)]
    return dict(size_ratio=ratio, expected=2 * np.pi / np.log(ratio), minimum=min(out), maximum=max(out), cases=len(out))


# ---------------------------------------------------------------- collective modes
def cavity_quarks():
    """Massless quark in a spherical bag: j_l(x) = +- j_(l+-1)(x), lowest state of kappa = -1, +1, -2 and the second of -1"""
    j = spherical_jn
    x = np.linspace(0.5, 7, 20001)
    root = lambda f, n: [brentq(f, a, b) for a, b in zip(x[:-1], x[1:]) if f(a) * f(b) < 0][n]
    s, p1, p3 = (lambda t: j(0, t) - j(1, t)), (lambda t: j(1, t) + j(0, t)), (lambda t: j(1, t) - j(2, t))
    return sorted([root(s, 0), root(p1, 0), root(p3, 0), root(s, 1)])


def cavity_gluons():
    """Colour-electric and colour-magnetic bag modes: TE (x j_l)' = 0 and TM j_l = 0 for l = 1, 2"""
    x = np.linspace(0.5, 8, 20001)
    root = lambda f: [brentq(f, a, b) for a, b in zip(x[:-1], x[1:]) if f(a) * f(b) < 0][0]
    d = lambda l: (lambda t: spherical_jn(l, t) + t * spherical_jn(l, t, True))
    return sorted([root(d(1)), root(d(2)), root(lambda t: spherical_jn(1, t)), root(lambda t: spherical_jn(2, t))])


def families():
    n = np.arange(2, 6)
    c = lambda w: [float(np.sqrt(m * m + w)) for m in range(4)]
    return {
        "circle, equal frame": c(2 / 3), "circle, transverse frame": c(1 / 2), "circle, longitudinal frame": c(1.0),
        "vortex loop (binormal flow)": list(n * np.sqrt(n * n - 1.0)),
        "elastic ring (inextensional)": list(n * (n * n - 1.0) / np.sqrt(n * n + 1.0)),
        "tension loop / closed string": [1.0, 2.0, 3.0, 4.0],
        "rotating string (linear trajectory)": list(np.sqrt([1.0, 2.0, 3.0, 4.0])),
        "rigid rotor": list(np.sqrt([2.0, 6.0, 12.0, 20.0])),
        "drop surface": [float(np.sqrt(l * (l - 1) * (l + 2))) for l in range(2, 6)],
        "bubble surface": [float(np.sqrt((l - 1) * (l + 1) * (l + 2))) for l in range(2, 6)],
        "bag, quark levels": cavity_quarks(), "bag, gluon modes": cavity_gluons(),
    }


def collective():
    out = {}
    for name, E in families().items():
        pairs = {f"{i}-{j}": 2 * np.pi / np.log(E[j] / E[i]) for i in range(4) for j in range(i + 1, 4)}
        gaps = np.diff(np.log(E))
        out[name] = dict(levels=[float(e) for e in E], first_pair_k=pairs["0-1"], pairs=pairs, second_difference=float(gaps[1] - gaps[0]), geometric=bool(np.allclose(gaps, gaps[0], rtol=0.02)))
    return out


# ---------------------------------------------------------------- sqrt 6
def sqrt6(col):
    ratios = np.array([np.log(v["levels"][j] / v["levels"][i]) for v in col.values() for i in range(4) for j in range(i + 1, 4)])
    first = np.array([np.log(v["levels"][1] / v["levels"][0]) for v in col.values()])
    t = np.log(ROOT6)
    near = lambda x, tol: int(np.sum(np.abs(x / t - 1) < tol))
    rng = np.arange(0.4, 1.6, 0.0005)  # any other target in the range of ln ratios
    chance = {str(tol): float(np.mean([np.any(np.abs(ratios / u - 1) < tol) for u in rng])) for tol in (0.002, 0.01, 0.05)}
    # ellipses of eccentricity e: which pairs of levels pass through mass ratio sqrt(6)?
    e = np.linspace(0, 0.98, 50)
    lev = []
    for q in e:
        _, L, kappa, _ = sample_curve(ellipse(q))
        lev.append(np.sqrt(spectrum(L, 2 / 3 * kappa**2, 8)))
    lev = np.array(lev)
    cross = []
    for i in range(8):
        for j in range(i + 1, 8):
            d = np.log(lev[:, j] / lev[:, i]) - t
            for a in np.flatnonzero(d[1:] * d[:-1] < 0):
                cross.append(dict(levels=[i, j], eccentricity=float(np.interp(0, *zip(*sorted([(d[a], e[a]), (d[a + 1], e[a + 1])]))))))
    exact = {name: [f"{i}-{j}" for i in range(4) for j in range(i + 1, 4) if abs(v["levels"][j] / v["levels"][i] / ROOT6 - 1) < 1e-9] for name, v in col.items()}
    return dict(k=2 * np.pi / t, exact={k: v for k, v in exact.items() if v}, pairs=len(ratios), within={str(x): near(ratios, x) for x in (0.002, 0.01, 0.05)}, first_pairs_within={str(x): near(first, x) for x in (0.002, 0.01, 0.05)},
                chance_that_a_random_target_is_hit=chance, ellipse_crossings=cross, ellipse_first_pair_max_ratio=float((lev[:, 1] / lev[:, 0]).max()))


def main(out):
    col = collective()
    r = dict(k0=OMEGA, similarity=similarity(), orbits=orbits(), collective=col, sqrt6=sqrt6(col))
    with open(out, "w") as f:
        f.write(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    main(sys.argv[1])
