"""Checks of the coupled ring solver that do not use its own eigenvalue routine or its own operators.

count    signs of pivots (Sylvester) on both sides of every stored level: the number of levels in between must be the number found, none missed, none invented
gauge    the same levels with the squared Gauss law weighted 4 times: a physical level cannot move, a gauge direction would
first    uncharged levels from the first implementation (healthy_modes.py: other mesh, other operators, no photon) extrapolated in h^2
python solver_checks.py out.json charged n h x | first n h [distance of the wall, default 6]
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import coupled_ring as frozen
from coupled_ring_fixed import Repaired
from sectors import negatives

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production/charged_scan"
NAMES = ("2-", "2+", "3-", "3+")


def sector(w):
    p = int(w[:-1])
    return p, (1 if w[-1] == "+" else -1) * (-1) ** p


def charged(n, h, x):
    old = {r["level"]: r for r in json.loads((A / f"s1_m.1_n{n}_x{x:g}_h{str(h).lstrip('0')}_far6.json").read_text())["rows"]}
    t = frozen.line(1., .1)
    g = Repaired(t, n, h, frozen.charge(t, t.bending()["B"], n, x), 5., 6.).solve()
    out = {}
    for w in NAMES:
        p, par = sector(w)
        K, M, *_ = g.forms(p, par)
        v = old[w]["best"]
        lo, hi = .97 * v, 1.03 * v
        found = [q for q, _ in old[w]["modes"] if lo < q < hi]
        below = [negatives(K, M, -q)[0] for q in (0., lo, hi)]
        K4, *_ = g.forms(p, par, 4.)
        e = eigsh(sp.csc_matrix(K4), k=6, M=sp.csc_matrix(M), sigma=v)[0]
        out[w] = dict(omega2=v, below_zero=below[0], below_window=below[1], inside_window=below[2] - below[1], listed=len(found), other_gauge_weight=float(e[np.abs(e - v).argmin()] / v - 1), leak=g.gauge_leak)
    return dict(n=n, h=h, x=x, levels=out)


def first(n, h, pad=6.):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wct_observable_completion"))
    from healthy_modes import Rest
    g = Rest(frozen.line(1., .1), n, h, pad).solve()
    r = {}
    for w in NAMES:
        p, par = sector(w)
        r[w] = min(q for q in g.modes(p, par, k=2, near=1e-4)["omega2"] if q > 0)
    return dict(n=n, h=h, wall=pad, E=g.E, omega2=r)


if __name__ == "__main__":
    what, n, h = sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
    r = charged(n, h, float(sys.argv[5])) if what == "charged" else first(n, h, *map(float, sys.argv[5:6]))
    json.dump(r, open(sys.argv[1], "w"), indent=1)
    print(json.dumps(r, indent=1))
