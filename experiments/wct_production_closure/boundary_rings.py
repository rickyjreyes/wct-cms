"""Softest levels of solved uncharged rings near the change of sign of the bending stiffness: for which s does a ring of n turns stop buckling?

omega^2 of 2+ and 2- at three meshes, line in h^2. Negative: the ring at rest is a saddle, it lowers its energy by becoming oval (2+) or by bending out of plane (2-).
python boundary_rings.py out.json n m2 s1,s2,...
"""
import json
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import coupled_ring as frozen
from coupled_ring_fixed import Repaired


def soft(g, p, par, guess):
    """The two lowest levels, searched from below zero (sectors.py counts negative directions by pivots where it matters)."""
    K, M, *_ = g.forms(p, par)
    v = np.sort(eigsh(sp.csc_matrix(K), k=2, M=sp.csc_matrix(M), sigma=guess)[0])
    return dict(omega2=float(v[0]), next=float(v[1]))


def main(out, n, m2, ss):
    n, m2, rows = int(n), float(m2), []
    for s in (float(v) for v in ss.split(",")):
        t = frozen.line(s, m2)
        B = t.bending()["B"]
        hs = [q * min(1., (s / .5) ** .5) for q in (.16, .125, .1)]
        r = []
        for h in hs:
            g = Repaired(t, n, h, 0., 5., 2.).solve()
            u = B / (t.E * g.R0 ** 4)
            r.append(dict(h=h, E=g.E, R=g.R, **{k: soft(g, 2, par, -.5 * abs(u) - 1e-3) for k, par in (("2+", 1), ("2-", -1))}))
        x = np.array(hs) ** 2
        lim = {k: float(np.polyfit(x, [q[k]["omega2"] for q in r], 1)[1]) for k in ("2+", "2-")}
        rows.append(dict(s=s, B=B, thin={"2+": 7.2 * u, "2-": 12 * u}, limit=lim, energy=float(np.polyfit(x, [q["E"] for q in r], 1)[1]), meshes=r))
        print(n, m2, s, "B %.3f" % B, {k: "%.5f (thin %.5f)" % (lim[k], rows[-1]["thin"][k]) for k in lim}, flush=True)
        json.dump(dict(n=n, m2=m2, rows=rows), open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
