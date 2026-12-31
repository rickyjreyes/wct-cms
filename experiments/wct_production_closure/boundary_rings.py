"""Softest levels of solved uncharged rings near the change of sign of the bending stiffness: for which s does a ring of n turns stop buckling?

omega^2 of the levels with two, three and four waves at three meshes, line in h^2. Negative: the ring at rest is a saddle and buckles.
python boundary_rings.py out.json n m2 s1,s2,... [factor on all three meshes]
"""
import json
import sys

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

import coupled_ring as frozen
from coupled_ring_fixed import Repaired
from realform import lu, real


LEVELS = {"2+": (2, 1, 7.2), "2-": (2, -1, 12.), "3+": (3, -1, 72.), "3-": (3, 1, 57.6), "4-": (4, -1, 240.), "4+": (4, 1, 3600 / 17)}


frozen.splu = lu


def soft(g, p, par, guess):
    """The lowest level, searched from below zero (sectors.py counts negative directions by pivots where it matters)."""
    K, M = real(*g.forms(p, par)[:2])
    f = lu(K - guess * M)
    return float(eigsh(K, k=2, M=M, sigma=guess, OPinv=LinearOperator(K.shape, f.solve, dtype=float))[0].min())


def main(out, n, m2, ss, finer=1.):
    n, m2, rows = int(n), float(m2), []
    for s in (float(v) for v in ss.split(",")):
        t = frozen.line(s, m2)
        B = t.bending()["B"]
        hs = [q * min(1., (s / .5) ** .5) for q in (.16 * float(finer), .125 * float(finer), .1 * float(finer))]
        r = []
        for h in hs:
            g = Repaired(t, n, h, 0., 5., 2.).solve()
            u = B / (t.E * g.R0 ** 4)
            r.append(dict(h=h, E=g.E, R=g.R, **{k: soft(g, p, par, -abs(a * u) - 1e-3) for k, (p, par, a) in LEVELS.items()}))
        x = np.array(hs) ** 2
        lim = {k: float(np.polyfit(x, [q[k] for q in r], 1)[1]) for k in LEVELS}
        rows.append(dict(s=s, B=B, thin={k: a * u for k, (_, _, a) in LEVELS.items()}, limit=lim, energy=float(np.polyfit(x, [q["E"] for q in r], 1)[1]), meshes=r))
        print(n, m2, s, "B %.3f" % B, {k: "%.5f (thin %.5f)" % (lim[k], rows[-1]["thin"][k]) for k in lim}, flush=True)
        json.dump(dict(n=n, m2=m2, rows=rows), open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
