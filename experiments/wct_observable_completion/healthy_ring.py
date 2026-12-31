"""Finite rings at rest in the healthy theory of tied_string.py, without the thin-line approximation.

Fields on (r, z): phi = X + i Y, sigma = Z exp(i n angle), X^2 + Y^2 + Z^2 = 1, gauge field (Ar, Az). The static energy is minimised directly from a
straight-line core bent round. Reflection z -> -z: X, Z, Az even; Y, Ar odd. The radius is not imposed.
With curved = False the same grid carries a straight line (r replaced by a constant), so the discretisation error drops out of the comparison
E(n) = min over q of 2 pi n E0(q)/q + pi B q/n, with E0(q) from the same grid and B from tied_string.py.
"""
import json
import sys

import numpy as np
import sympy as sy
from scipy.optimize import minimize

from tied_string import rest


def _local():
    v = X, Y, Z, Xr, Yr, Zr, Xz, Yz, Zz, Ar, Az, C = sy.symbols("X Y Z Xr Yr Zr Xz Yz Zz Ar Az C")
    k2, s, m2, e2 = sy.symbols("k2 s m2 e2")                          # k2 = n^2/r^2
    a = (Xr + Ar * Y, Yr - Ar * X, Zr)
    b = (Xz + Az * Y, Yz - Az * X, Zz)
    dot = lambda p, q: sum(i * j for i, j in zip(p, q))
    e = dot(a, a) + dot(b, b) + k2 * Z ** 2 + s * (dot(a, a) * dot(b, b) - dot(a, b) ** 2 + k2 * Z ** 2 * (dot(a, a) + dot(b, b))) + C ** 2 / (2 * e2) + m2 * Z ** 2
    return sy.lambdify((*v, k2, s, m2, e2), [e] + [sy.diff(e, i) for i in v], "numpy", cse=True)


LOCAL = _local()


class Ring:
    def __init__(self, n, R, h, pad, s, m2, e2, curved=True, q=None):
        self.n, self.h, self.p = n, h, (s, m2, e2)
        i0 = 0 if curved else int(round((R - pad) / h))
        self.r = h * (np.arange(i0, int(round((R + pad) / h))) + .5)
        self.z = h * (np.arange(int(round(pad / h))) + .5)
        self.R0 = R
        if curved:
            self.w, self.k2 = 2 * np.pi * self.r, n * n / self.r ** 2
        else:
            self.w, self.k2 = 0 * self.r + 1., 0 * self.r + q * q     # energy per length
        self.curved = curved
        self.sh = (len(self.r), len(self.z))

    def start(self, t):
        rr, zz = np.meshgrid(self.r - self.R0, self.z, indexing="ij")
        d = np.hypot(rr, zz)
        f, a = np.interp(d, t.x, t.f), np.interp(d, t.x, t.a)
        c, s = rr / d, zz / d                                          # angle measured from the outward direction
        g = (1 - a) / d                                                # vector potential along the angle; phase = angle
        M = np.array([np.sin(f) * c, np.sin(f) * s, np.cos(f)])
        A = np.array([-g * s, g * c])
        # gauge: turn the phase to zero far away outside; on the lattice this is only needed at the edge, where phi = 1 is not imposed
        return np.concatenate([M.ravel(), A.ravel()])

    def energy(self, u):
        nr, nz = self.sh
        M, A = u[:3 * nr * nz].reshape(3, nr, nz), u[3 * nr * nz:].reshape(2, nr, nz)
        L = np.sqrt((M ** 2).sum(0))
        N = M / L
        F = np.concatenate([N, A])                                     # X Y Z Ar Az
        par = (1, -1, 1, -1, 1)
        G = np.concatenate([np.array([p * f[:, :1] for f, p in zip(F, par)]), F], 2)     # ghost row below z = 0
        dr = (G[:, 1:] - G[:, :-1]) / self.h
        dz = (G[:, :, 1:] - G[:, :, :-1]) / self.h
        E, gG = 0., np.zeros_like(G)
        hh = 2 * self.h ** 2 / 4                                       # both halves in z; mean of four corner rules
        for a in (0, 1):                                               # node is the lower or upper end of its r edge
            for b in (0, 1):
                sr = slice(0, nr - 1) if a == 0 else slice(1, nr)
                sz = slice(1, nz) if b == 0 else slice(1, nz + 1)
                V = G[:, sr, sz]
                Dr = dr[:, :, sz]
                Dz = dz[:, sr, 1:] if b == 0 else dz[:, sr, :]
                w, k2 = self.w[sr][:, None] * hh, self.k2[sr][:, None]
                o = LOCAL(V[0], V[1], V[2], Dr[0], Dr[1], Dr[2], Dz[0], Dz[1], Dz[2], V[3], V[4], Dz[3] - Dr[4], k2, *self.p)
                E += float((w * o[0]).sum())
                g = [w * x for x in o[1:]]
                for k, x in ((0, g[0]), (1, g[1]), (2, g[2]), (3, g[9]), (4, g[10])):
                    gG[k][sr, sz] += x
                for k, x in ((0, g[3]), (1, g[4]), (2, g[5]), (4, -g[11])):
                    gG[k][1:, sz] += x / self.h
                    gG[k][:-1, sz] -= x / self.h
                up = slice(2, nz + 1) if b == 0 else slice(1, nz + 1)
                dn = slice(1, nz) if b == 0 else slice(0, nz)
                for k, x in ((0, g[6]), (1, g[7]), (2, g[8]), (3, g[11])):
                    gG[k][sr, up] += x / self.h
                    gG[k][sr, dn] -= x / self.h
        gF = gG[:, :, 1:]
        for k, p in enumerate(par):
            gF[k][:, 0] += p * gG[k][:, 0]
        gN = gF[:3]
        gM = (gN - N * (N * gN).sum(0)) / L
        return E, np.concatenate([gM.ravel(), gF[3:].ravel()])

    def solve(self, t, maxiter=6000):
        o = minimize(self.energy, self.start(t), jac=True, method="L-BFGS-B", options=dict(maxiter=maxiter, maxfun=2 * maxiter, ftol=1e-14, gtol=1e-6, maxcor=40))
        nr, nz = self.sh
        M = o.x[:3 * nr * nz].reshape(3, nr, nz)
        N = M / np.sqrt((M ** 2).sum(0))
        w = (self.w[:, None] * N[2] ** 2)
        rr = self.r[:, None]
        return dict(E=float(o.fun), gradient=float(np.abs(o.jac).max()), steps=int(o.nit), radius=float((w * rr).sum() / w.sum()), core=float(N[2].max()),
                    axis=float(np.abs(N[2][0]).max()), charge=float(self.charge(N)))

    def charge(self, N):
        """Degree of the map to the three-sphere divided by n: winding of phi round the core, seen as the flux of the solid angle."""
        X, Y = N[0], N[1]
        rho = X ** 2 + Y ** 2
        ang = np.unwrap(np.arctan2(Y[:, 0], X[:, 0]))
        path = np.concatenate([np.arctan2(Y[0, :], X[0, :]), np.arctan2(Y[:, -1], X[:, -1]), np.arctan2(Y[::-1, :][0], X[::-1, :][0])[::-1]])
        d = np.diff(path)
        d = (d + np.pi) % (2 * np.pi) - np.pi
        return -2 * d.sum() / (2 * np.pi) if rho.min() > -1 else ang[-1]


def main(out, n, h, s=1., m2=.1, e2=1., pad=6., lo=1.3, hi=1.7):
    t, c = rest(lo, hi, s=s, m2=m2, e2=e2, n=300)
    B = t.bending()["B"]
    R = n / t.q
    qs = t.q * np.array([.93, 1., 1.07])
    lines = [Ring(n, R=pad + h, h=h, pad=pad, s=s, m2=m2, e2=e2, curved=False, q=q).solve(t, 2500) for q in qs]
    y = np.array([x["E"] for x in lines]) / qs                        # energy per turn / 2 pi; least where the tension vanishes on this grid
    c2, c1, c0 = np.polyfit(qs, y, 2)
    q0, low = -c1 / (2 * c2), c0 - c1 ** 2 / (4 * c2)
    g = Ring(n, R=R, h=h, pad=min(pad, 1e9), s=s, m2=m2, e2=e2)
    # check the gradient once
    u = g.start(t)
    d = np.random.default_rng(0).normal(size=len(u)) * 1e-6
    e = (g.energy(u + d)[0] - g.energy(u - d)[0]) / 2 / (g.energy(u)[1] @ d) - 1
    ring = g.solve(t)
    thin = 2 * np.pi * n * low
    r = dict(n=n, h=h, s=s, m2=m2, q=t.q, q_grid=float(q0), B=B, E_line=t.E, lines=lines, ring=ring, R_thin=n / float(q0), thin=float(thin), excess=float(ring["E"] - thin),
             predicted=float(np.pi * B * q0 / n), gradient_check=float(e))
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1], int(sys.argv[2]), *(float(x) for x in sys.argv[3:]))))
