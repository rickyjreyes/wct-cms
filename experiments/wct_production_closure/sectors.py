"""Second variation of the ring's energy in every angular sector, not only the three-wave ones (test G5), and energies of small rings (G7).

On the lattice the constrained second variation is a polynomial in the angular number, Q(p) = A + p B + p^2 C with C >= 0: each angular derivative brings one p, and
the Gauss term is a square of something linear in p. So Q(p + 1) - Q(p) = B + (2 p + 1) C. Once B + 2 p0 C >= 0, Q grows with p from p0 on, and a positive Q(p0) covers
all p >= p0. Below p0 every sector is computed. With only symmetry zero modes left, the ring is a strict minimum of the energy at fixed ring number up to its
symmetries, and energy conservation keeps small disturbances small (Lagrange-Dirichlet; on the lattice, where the phase space has finite dimension).
"""
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import coupled_ring as frozen
from coupled_ring_fixed import Repaired
from realform import phases


def negatives(K, M, below=0.):
    """Number of eigenvalues of K v = w M v below -below: signs of the pivots of a symmetric elimination (Sylvester), so none can be missed."""
    A = sp.csc_matrix(K + below * M)
    A = (A + A.conj().T) / 2
    if (D := phases(A)) is not None:                                  # same signature, a quarter of the work
        A = (D.conj() @ A @ D).real
    f = splu(sp.csc_matrix(A), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True))
    if not np.array_equal(f.perm_r, f.perm_c):
        raise RuntimeError("pivoting broke the symmetry")
    d = f.U.diagonal()
    return int((d.real < 0).sum()), float(np.abs(np.imag(d) / d.real).max())


def solve(n, x, h, pad, far, s=1., m2=.1):
    t = frozen.line(s, m2)
    B = t.bending()["B"]
    return Repaired(t, n, h, frozen.charge(t, B, n, x), pad, far).solve(), t, B


def tail(g, par, tops=(8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384)):
    """Checks that Q is quadratic in p and finds the first p0 of the list with B + 2 p0 C >= 0."""
    Q = {p: g.forms(p, par) for p in (1, 2, 3, 5)}
    M = Q[1][1]
    q = {p: v[0] for p, v in Q.items()}
    C = (q[3] - 2 * q[2] + q[1]) / 2
    B = q[2] - q[1] - 3 * C
    miss = abs(q[1] + 4 * B + 24 * C - q[5]).max() / abs(q[5]).max()
    out = {}
    for p0 in tops:
        out[p0] = negatives(B + 2 * p0 * C, M)[0]
        if out[p0] == 0:
            return dict(quadratic_error=float(miss), negative_directions=out, p0=p0)
    return dict(quadratic_error=float(miss), negative_directions=out, p0=None)


def main(out, what, n, x, h, *rest):
    n, t0 = int(n), time.time()
    x, h = float(x), float(h)
    if what == "energy":                                              # G7: small rings
        g, *_ = solve(n, 0., h, 6., 2.)
        E, _ = g.energy()
        r = dict(n=n, h=h, E=g.E, per_turn=g.E / n, R=g.R, force=g.force)
    elif what == "tail":
        g, *_ = solve(n, x, h, 5., 6. if x else 2.)
        r = dict(n=n, x=x, h=h, par=int(rest[0]), **tail(g, int(rest[0])))
    elif what == "count":                                             # sectors p = a, a + step, ... <= b, one reflection
        g, *_ = solve(n, x, h, 5., 6. if x else 2.)
        par, a, b, step = (int(v) for v in rest)
        rows = []
        for p in range(a, b + 1, step):
            K, M, *_ = g.forms(p, par)
            eps = 2e-3 if p < 2 else 0.                               # p = 0, 1 hold the symmetry modes, which the mesh moves off zero by 1e-4 or less
            rows.append(dict(p=p, below=eps, negative=negatives(K, M, eps)[0], leak=g.gauge_leak))
        r = dict(n=n, x=x, h=h, par=par, E=g.E, R=g.R, rows=rows)
    elif what == "full":                                              # other couplings, no charge: tail and every sector below it in one go
        par, s, m2 = int(rest[0]), float(rest[1]), float(rest[2])
        g, t, B = solve(n, x, h, 5., 6. if x else 2., s, m2)
        e = tail(g, par)
        rows = []
        for p in range(0, e["p0"] + 1):
            K, M, *_ = g.forms(p, par)
            rows.append(dict(p=p, below=2e-3 if p < 2 else 0., negative=negatives(K, M, 2e-3 if p < 2 else 0.)[0], leak=g.gauge_leak))
        r = dict(n=n, x=x, h=h, s=s, m2=m2, par=par, E=g.E, R=g.R, B=B, **e, rows=rows)
    else:
        raise SystemExit(what)
    r["seconds"] = time.time() - t0
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:])
    print({k: v for k, v in r.items() if k != "rows"})
    for w in r.get("rows", []):
        print(w["p"], w["negative"], "leak %.0e" % w["leak"])
