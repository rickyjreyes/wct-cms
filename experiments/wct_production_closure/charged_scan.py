"""Amendment 2 of Protocol G: levels of the charged ring with mesh extrapolation and with ring modes told apart from standing light waves of the box.

A mode is labelled by its matter share: the part of its kinetic norm that is not in the photon field. Standing waves of the box have a share near 0. When a ring
level lies close to one of them the two mix; the share-weighted mean of omega^2 over the neighbours is then used, which the mixing leaves unchanged.
python charged_scan.py out.json n h x s m2 far levels
"""
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import coupled_ring as frozen
from coupled_ring_fixed import Repaired
from loop_field import levels


def ring_level(g, p, par, guess, k=8):
    K, M, C, P, _ = g.forms(p, par)
    val, vec = eigsh(sp.csc_matrix(K), k=k if g.photon else 3, M=sp.csc_matrix(M), sigma=guess)
    share = np.ones(len(val))
    if g.photon:
        at = np.nonzero(np.asarray(abs(P[7 * g.N:]).sum(0)).ravel())[0]                # columns of the photon field
        light = sp.csr_matrix(M)[at][:, at]
        share = np.array([1 - (vec[at, i].conj() @ (light @ vec[at, i])).real / (vec[:, i].conj() @ (M @ vec[:, i])).real for i in range(len(val))])
    use = share > .02
    use &= np.abs(val - guess) < 1.5 * abs(guess) + 1e-4
    vol = np.tile(np.outer(4 * np.pi * g.r * g.cr, g.cz).ravel(), 1 + g.photon)
    b = int(np.argmax(share * use))
    return dict(omega2=float((val * share)[use].sum() / share[use].sum()), best=float(val[b]), share=float(share[b]), total_share=float(share[use].sum()), modes=[[float(v), float(q)] for v, q in sorted(zip(val, share))],
                gauss=float((np.abs(C @ vec[:, b]) ** 2 / vol).sum()), leak=g.gauge_leak)


def main(out, n, h, x, s=1., m2=.1, far=6., names="2-,2+,3-,3+"):
    t0 = time.time()
    n = int(n)
    t = frozen.line(float(s), float(m2))
    B = t.bending()["B"]
    k = frozen.charge(t, B, n, float(x))
    g = Repaired(t, n, float(h), k, 5., float(far)).solve()
    table, _ = levels(5)
    unit = B / (t.E * g.R0 ** 4)
    rows = []
    for w in names.split(","):
        p = int(w[:-1])
        par = (1 if w[-1] == "+" else -1) * (-1) ** p
        a, b = (0., 0.) if p < 2 else (float(v) for v in table[w][:2])
        guess = unit * (a + b * float(x)) if p > 1 else -1e-3
        rows.append(dict(level=w, thin=unit * a, shift_thin=unit * b * float(x), **ring_level(g, p, par, guess)))
    r = dict(n=n, h=float(h), x=float(x), s=float(s), m2=float(m2), far=float(far), k=k, unit=unit, E=g.E, R=g.R, current=g.current(), force=g.force, rows=rows, seconds=time.time() - t0)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:])
    print({k: v for k, v in r.items() if k != "rows"})
    for w in r["rows"]:
        print(w["level"], "%.5e best %.5e share %.3f total %.3f thin %.5e" % (w["omega2"], w["best"], w["share"], w["total_share"], w["thin"] + w["shift_thin"]), "leak %.0e" % w["leak"])
