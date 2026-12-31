"""Rigorous lower bound on the energy of everything that carries ring number n, and what it means for production thresholds. Derived after Protocol G.

Units F/g, lengths 1/(gF): e = |Dn|^2 + s (areas)^2 + B^2/2 + m2 |sigma|^2, D = d - i V on phi. The photon is left out (it lowers a neutral ring by its
magnetic self-energy; see the coupled solver for the size).

1. Degree: 2 pi^2 n = int det(n, D1 n, D2 n, D3 n) - (1/2) int B . j,  j = Im(sigma* grad sigma), |j| <= |D sigma|.
2. With principal stretches l1, l2, l3 of n: |Dn|^2 = l1^2 + l2^2 + l3^2, areas^2 = sum (li lj)^2, det = l1 l2 l3.
3. For every split 0 < w < 1:  (1 - w) sum l^2 + s sum (li lj)^2 >= 6 sqrt(s (1 - w)) |l1 l2 l3|,   B^2/2 + w |D sigma|^2 >= sqrt(2 w) |B| |D sigma|.
4. Equal weights at w = 9 s/(9 s + 2):   E(n) >= 12 pi^2 sqrt(2 s/(9 s + 2)) |n|.
5. A ring counts as described by the action only if m_V = sqrt2 g F is below the unitarity energy r F, so g <= r/sqrt2. Any single partial wave bounds r from above.
"""
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sy

from vertices import reach


def degree_identity():
    """Volume form minus its covariant version, on S^3 with phi = cos(t) exp(i a), sigma = sin(t) exp(i c), pulled back to a general map, equals -(1/2) curl V . j
    up to a divergence. Returns the remainder, which must vanish."""
    x = sy.symbols("x y z")
    t, a, c = (sy.Function(k)(*x) for k in "tac")
    V = [sy.Function(f"V{i}")(*x) for i in range(3)]
    d = lambda f: [sy.diff(f, i) for i in x]
    det = lambda *r: sy.Matrix(r).det()
    dt, da, dc = d(t), d(a), d(c)
    weight = sy.sin(t) * sy.cos(t)
    vol, cov = weight * det(dt, da, dc), weight * det(dt, [p - q for p, q in zip(da, V)], dc)
    j = [sy.sin(t) ** 2 * p for p in dc]
    curl = [sy.diff(V[(i + 2) % 3], x[(i + 1) % 3]) - sy.diff(V[(i + 1) % 3], x[(i + 2) % 3]) for i in range(3)]
    cross = [j[(i + 1) % 3] * V[(i + 2) % 3] - j[(i + 2) % 3] * V[(i + 1) % 3] for i in range(3)]
    div = sum(sy.diff(cross[i], x[i]) for i in range(3))
    return sy.simplify(sy.expand(vol - cov + sum(p * q for p, q in zip(j, curl)) / 2 + div / 2))


def volume_is_det():
    """det(n, dn, dn, dn) = sin t cos t det(dt, dc, da): the volume form up to orientation, which only fixes the sign of n."""
    t, a, c = sy.symbols("t a c")
    n = sy.Matrix([sy.cos(t) * sy.cos(a), sy.cos(t) * sy.sin(a), sy.sin(t) * sy.cos(c), sy.sin(t) * sy.sin(c)])
    return sy.simplify(sy.Matrix.hstack(n, n.diff(t), n.diff(c), n.diff(a)).det() - sy.sin(t) * sy.cos(t))


def squares():
    """Step 3 as sums of squares; step 4: the two weights agree. All three must vanish."""
    a, b, c, k, r, B, S, w, s = sy.symbols("a b c k r B S w s", positive=True)      # k^2 = 1 - w, r^2 = s
    one = k ** 2 * (a * a + b * b + c * c) + r ** 2 * (a * a * b * b + b * b * c * c + a * a * c * c) - 6 * k * r * a * b * c
    one -= (k * a - r * b * c) ** 2 + (k * b - r * a * c) ** 2 + (k * c - r * a * b) ** 2
    two = B ** 2 / 2 + w * S ** 2 - sy.sqrt(2 * w) * B * S - (B / sy.sqrt(2) - sy.sqrt(w) * S) ** 2
    w0 = 9 * s / (9 * s + 2)                                          # weight of det: 6 sqrt(s (1 - w)); of |B||D sigma|/2: 2 sqrt(2 w)
    return [sy.expand(one), sy.simplify(sy.expand(two)), sy.simplify(36 * s * (1 - w0) - 8 * w0), sy.simplify(36 * s * (1 - w0) - 72 * s / (9 * s + 2))]


def per_turn(s):
    return 12 * np.pi ** 2 * np.sqrt(2 * s / (9 * s + 2))


def pair_floor(c):
    """Lower bound on 2 E(n)/(n E_U) from step 5, with E_U bounded above by the two waves I = J = 0 and I = J = 1 (F = 1, f^2 = 2)."""
    r2 = (np.sqrt(16 + 4608 * np.pi * c) - 4) / (6 * c)               # s (3 c s + 4) = 384 pi
    if 768 * np.pi * c <= 36:
        r2 = min(r2, (6 - np.sqrt(36 - 768 * np.pi * c)) / (4 * c))   # s (6 - 2 c s) = 96 pi
    return 2 * 12 * np.pi ** 2 * np.sqrt(4 * c / (9 * c * r2 + 4)) / np.sqrt(r2), np.sqrt(r2)


def floor_shape():
    """pair_floor in closed form on both branches. With u = c E^2 on the first: Q^2 ~ u (3 - u)^2/(9 u + 4), rises to one maximum and falls until u = 3/2, so its
    minimum on [u0, 3/2] is at an end. With w = sqrt(16 + 4608 pi c) on the second: Q^2 ~ (w - 4)(w + 4)^2/(3 w/2 - 2), growing for w > 4."""
    u, w = sy.symbols("u w", positive=True)
    one = sy.factor(sy.diff(u * (3 - u) ** 2 / (9 * u + 4), u))
    roots = [r for r in sy.Poly(sy.numer(one), u).nroots() if r.is_real and 0 < r < sy.Rational(3, 2)]
    v = sy.symbols("v", positive=True)                                # w = 4 + v
    two = sy.numer(sy.together(sy.diff((w - 4) * (w + 4) ** 2 / (3 * w / 2 - 2), w).subs(w, 4 + v)))
    grows = all(k > 0 for k in sy.Poly(sy.expand(two), v).all_coeffs())
    return dict(turning_points=[float(r) for r in roots], second_branch_grows=bool(grows))


def main(out, *regions):
    r = dict(identity=str(degree_identity()), volume=str(volume_is_det()), squares=[str(v) for v in squares()], shape=floor_shape())
    c = np.geomspace(1e-4, 100, 1500)
    q = np.array([pair_floor(v)[0] for v in c])
    first = float(c[np.nonzero(q < 1)[0].max() + 1])                  # from here on the pair threshold is above the cutoff for one turn
    r["pair_floor"] = {str(v): pair_floor(v)[0] for v in (1e-4, 3e-4, 1e-3, 3e-3, .01, .03, .1, .3, 1., 3., 10.)}
    r["c_where_pairs_leave_the_domain"] = first
    r["least_floor_beyond"] = float(q[c >= first].min())
    r["reach_bound_ok"] = bool(all(reach(v) <= pair_floor(v)[1] * (1 + 1e-6) for v in (.001, .003, .01, .02, .03, .1, 1., 10.)))
    rows = [x for p in regions for x in json.load(open(p))]
    r["rings"] = dict(points=len(rows), all_above=bool(all(x["K0"] > per_turn(x["s"]) for x in rows)),
                      least_ratio=min(x["K0"] / per_turn(x["s"]) for x in rows), c_least=min(x["s"] / x["g_max"] ** 2 for x in rows))
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1))
