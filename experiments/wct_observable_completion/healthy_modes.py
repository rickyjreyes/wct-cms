"""Vibrations of a finite ring at rest in the healthy theory of tied_string.py, from the linearised field equations on the relaxed ring.

No thin-line step: all seven fields n = (Re phi, Im phi, sigma exp(-i n angle)) on |n| = 1 and A = (Ar, Aphi, Az), perturbation exp(i p angle), either
reflection z -> -z. Gauge potentials live on the links of the (r, z) grid, so the lattice energy is exactly gauge invariant and a shifted ring costs nothing.
Static form K: half the second variation of the energy on the sphere. Inertia M: n_t G n_t + A_t^2/(2 e^2), with the Skyrme part of G.
In the gauge A_0 = 0 a true mode obeys Gauss's law: it is M-orthogonal to every gauge direction. The square of Gauss's law is added to K; it lifts the gauge
directions and leaves true modes where they are. K >= 0 in every sector, with only the symmetry zero modes, makes the ring a local energy minimum.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp
import sympy as sy
from scipy.sparse.linalg import eigsh, splu

from tied_string import rest


def _local():
    v = sy.symbols("u0:25")   # n | n at r neighbour | n at z neighbour | Ar, Ar one row on | Az, Az one column on | Aphi here, r, z neighbour | d_phi n | d_phi Ar, Az
    r, rn, h, a, b, k, s, m2, e2 = par = sy.symbols("r rn h a b k s m2 e2")
    n, nr, nz, dn = v[:4], v[4:8], v[8:12], v[19:23]

    def link(x, A, sign):                                             # sign (exp(-i sign h A) x - n) / h
        c, q = sy.cos(sign * h * A), sy.sin(sign * h * A)
        y = (c * x[0] + q * x[1], c * x[1] - q * x[0], x[2], x[3])
        return [sign * (i - j) / h for i, j in zip(y, n)]
    D = [link(nr, v[12], a), [dn[0] / r + v[16] * n[1], dn[1] / r - v[16] * n[0], (dn[2] - k * n[3]) / r, (dn[3] + k * n[2]) / r], link(nz, v[14], b)]
    dot = lambda x, y: sum(i * j for i, j in zip(x, y))
    B = (v[24] / r - b * (v[18] - v[16]) / h, b * (v[13] - v[12]) / h - a * (v[15] - v[14]) / h, (a * (rn * v[17] - r * v[16]) / h - v[23]) / r)
    e = sum(dot(x, x) for x in D) + dot(B, B) / (2 * e2) + m2 * (n[2] ** 2 + n[3] ** 2)
    e += s * sum(dot(D[i], D[i]) * dot(D[j], D[j]) - dot(D[i], D[j]) ** 2 for i, j in ((0, 1), (0, 2), (1, 2)))
    G = [[(1 + s * sum(dot(x, x) for x in D) if i == j else 0) - s * sum(x[i] * x[j] for x in D) for j in range(4)] for i in range(4)]
    P = (*v, *par)
    g = [sy.diff(e, x) for x in v]
    H = [(i, j, sy.diff(g[i], v[j])) for i in range(25) for j in range(i, 25)]
    H = [q for q in H if q[2] != 0]
    lam = lambda x: sy.lambdify(P, x, "numpy", cse=True)
    return lam([e, *g]), [(i, j) for i, j, _ in H], lam([q[2] for q in H]), lam([G[i][j] for i in range(4) for j in range(4)])


_F = []
FIELD = [0, 1, 2, 3] * 3 + [4, 4, 6, 6, 5, 5, 5, 0, 1, 2, 3, 4, 6]
BASE = np.array([1, -1, 1, 1, -1, -1, 1])                             # reflection of the seven fields in the even sector


class Rest:
    def __init__(self, t, n, h, pad=6.):
        if not _F:
            _F.extend(_local())
        self.n, self.h, self.p, self.R0 = n, h, (t.s, t.m2, t.e2), n / t.q
        self.r = h * (np.arange(int(round((self.R0 + pad) / h))) + .5)
        self.z = h * (np.arange(int(round(pad / h))) + .5)
        self.sh = nr, nz = len(self.r), len(self.z)
        self.N = nr * nz
        rr, zz = np.meshgrid(self.r - self.R0, self.z, indexing="ij")
        d = np.hypot(rr, zz)
        f = np.interp(d, t.x, t.f)
        F = np.zeros((7, nr, nz))
        F[0], F[1], F[2] = np.sin(f) * rr / d, np.sin(f) * zz / d, np.cos(f)
        pot = lambda x, y: (1 - np.interp(np.hypot(x, y), t.x, t.a)) / np.hypot(x, y) ** 2
        F[4] = -pot(rr + h / 2, zz) * zz
        F[6] = pot(rr, zz - h / 2) * rr
        self.F = F.reshape(7, -1)

    def pick(self, a, b, par):
        """Operators that carry the seven fields to the 25 local arguments of one corner; par: reflection of the seven fields."""
        nr, nz = self.sh
        up = lambda m: sp.diags([np.ones(m - 1)], [1], format="csr")
        Ir, Iz = sp.identity(nr, format="csr"), sp.identity(nz, format="csr")
        Rn = up(nr) if a > 0 else up(nr).T
        Rl = Ir if a > 0 else up(nr).T                                # Ar[i] sits between i and i + 1

        def Zn(q):
            m = sp.lil_matrix(up(nz) if b > 0 else up(nz).T)
            if b < 0:
                m[0, 0] = q
            return sp.csr_matrix(m)
        Zl = up(nz) if b > 0 else Iz                                  # Az[j] sits between j - 1 and j; Az[0] on the mirror
        K = lambda x, y: sp.kron(x, y, format="csr")
        one = K(Ir, Iz)
        return [one] * 4 + [K(Rn, Iz)] * 4 + [K(Ir, Zn(q)) for q in par[:4]] + [K(Rl, Iz), K(Rl, Zn(par[4])), K(Ir, Zl), K(Rn, Zl), one, K(Rn, Iz), K(Ir, Zn(par[5]))] + [one] * 4 + [K(Rl, Iz), K(Ir, Zl)]

    def corners(self):
        nr, nz = self.sh
        for a in (1, -1):
            for b in (1, -1):
                w = np.ones((nr, nz))
                w[-1 if a > 0 else 0] = 0
                if b > 0:
                    w[:, -1] = 0
                w = (w * 2 * np.pi * self.r[:, None] * self.h ** 2 / 2).ravel()
                r = np.repeat(self.r, nz)
                yield a, b, w, (r, r + a * self.h, self.h, a, b, self.n, *self.p)

    def energy(self, F=None):
        F = self.F if F is None else F
        E, g = 0., np.zeros((7, self.N))
        for a, b, w, pr in self.corners():
            op = self.pick(a, b, BASE)
            arg = [0 * F[0] if i > 18 else o @ F[k] for i, (o, k) in enumerate(zip(op, FIELD))]
            e = [np.broadcast_to(np.asarray(x, float), self.N) for x in _F[0](*arg, *pr)]
            E += float(w @ e[0])
            for i in range(19):
                g[FIELD[i]] += op[i].T @ (w * e[1 + i])
        return E, g

    def tangent(self):
        x, y, s = self.F[:3]
        o = np.zeros(self.N)
        d = np.array([-y, x]) / np.hypot(x, y)
        T = np.array([[d[0], d[1], o, o], [d[1] * s, -d[0] * s, d[0] * y - d[1] * x, o], [o, o, o, o + 1]])
        one = sp.identity(self.N)
        return sp.bmat([[sp.diags(T[c][i]) for c in range(3)] + [None] * 3 if i < 4 else [None] * 3 + [one if i - 4 == j else None for j in range(3)] for i in range(7)], format="csr")

    def forms(self, p, par, c=1.):
        """K with the squared Gauss law, M, the Gauss operator, on the free real directions (columns of the returned projector)."""
        N, F, sign = self.N, self.F, BASE * par
        blank = lambda: sp.csr_matrix((N, N), dtype=complex)
        K, M = [[blank() for _ in range(7)] for _ in range(7)], [[blank() for _ in range(7)] for _ in range(7)]
        grad = self.energy()[1]
        for a, b, w, pr in self.corners():
            op = self.pick(a, b, BASE)
            arg = [0 * F[0] if i > 18 else o @ F[k] for i, (o, k) in enumerate(zip(op, FIELD))]
            op = self.pick(a, b, sign)
            op = [1j * p * o if i > 18 else o for i, o in enumerate(op)]
            for (i, j), x in zip(_F[1], _F[2](*arg, *pr)):
                t = op[i].conj().T @ sp.diags(w * np.broadcast_to(np.asarray(x, float), N) / 2) @ op[j]
                fi, fj = FIELD[i], FIELD[j]
                K[fi][fj] = K[fi][fj] + t
                if i != j:
                    K[fj][fi] = K[fj][fi] + t.conj().T
            for q, x in enumerate(_F[3](*arg, *pr)):
                M[q // 4][q % 4] = M[q // 4][q % 4] + sp.diags(w * np.broadcast_to(np.asarray(x, float), N))
            for i, f in ((12, 4), (16, 5), (14, 6)):
                M[f][f] = M[f][f] + op[i].T @ sp.diags(w / (2 * self.p[2])) @ op[i]
        mu = (grad[:4] * F[:4]).sum(0) / 2
        for i in range(4):
            K[i][i] = K[i][i] - sp.diags(mu)
        P = self.tangent()
        used = np.ones((6, *self.sh), bool)
        used[3, -1] = False                                           # no link beyond the last column
        if par < 0:
            used[5, :, 0] = False                                     # Az on the mirror vanishes when it is odd
        P = sp.csc_matrix(P)[:, used.ravel()]
        up = lambda m: sp.diags([-np.ones(m), np.ones(m - 1)], [0, 1], format="csr") / self.h
        zb = sp.lil_matrix(-up(self.sh[1]).T)
        zb[0, 0] = (1 + par) / self.h                                 # gauge function has reflection -par
        one = sp.identity(N)
        dr = sp.kron(up(self.sh[0]), sp.identity(self.sh[1]))
        X = sp.vstack([sp.diags(-F[1]), sp.diags(F[0]), 0 * one, 0 * one, dr, 1j * p * sp.diags(np.repeat(1 / self.r, self.sh[1])), sp.kron(sp.identity(self.sh[0]), sp.csr_matrix(zb))], format="csr")
        K, M = sp.bmat(K, format="csr"), sp.bmat(M, format="csr")
        C = X.conj().T @ M @ P
        vol = np.repeat(self.r, self.sh[1]) * 2 * np.pi * 2 * self.h ** 2
        self.gauge_leak = float(abs(P.T @ K @ X).max())               # gauge directions are flat only on a solution
        return P.T @ K @ P + c * C.conj().T @ sp.diags(1 / vol) @ C, P.T @ M @ P, C, P, grad

    def solve(self, tol=1e-9, steps=60):
        shift, (E, g) = .1, self.energy()
        for it in range(steps):
            K, M, _, P, g = self.forms(0, 1)
            gt = P.T @ g.ravel()
            self.force = float(np.abs(gt).max())
            if self.force < tol:
                break
            while True:
                v = splu(sp.csc_matrix((K + (shift + 1e-9) * M).real)).solve(-gt / 2)
                v *= min(1, .3 / np.abs(v).max())
                F = self.F + (P @ v).reshape(7, -1)
                F[:4] /= np.sqrt((F[:4] ** 2).sum(0))
                En = self.energy(F)[0]
                if En <= E + 1e-9 * abs(E):
                    break
                shift = max(4 * shift, 1e-3)
                if shift > 1e6:
                    raise RuntimeError("no descent")
            self.F, E, shift = F, En, shift / 8
        self.E, self.steps = E, it
        w = self.F[2].reshape(self.sh) ** 2 * self.r[:, None]
        self.R = float((w * self.r[:, None]).sum() / w.sum())
        return self

    def modes(self, p, par, k=3, near=-1e-3):
        K, M, C, *_ = self.forms(p, par)
        val, vec = eigsh(sp.csc_matrix(K), k=k, M=sp.csc_matrix(M), sigma=near)
        i = np.argsort(val)
        vol = np.repeat(self.r, self.sh[1]) * 4 * np.pi * self.h ** 2
        return dict(p=p, par=par, omega2=val[i].tolist(), gauss=[float((np.abs(C @ vec[:, a]) ** 2 / vol).sum()) for a in i], gauge_leak=self.gauge_leak, hermitian=float(abs(K - K.conj().T).max()))


def main(out, n, h, pmax=5, s=1., m2=.1, e2=1., pad=6., lo=1.3, hi=1.7):
    n, pmax = int(n), int(pmax)
    t, _ = rest(lo, hi, s=s, m2=m2, e2=e2, n=300)
    B = t.bending()["B"]
    g = Rest(t, n, h, pad).solve()
    rows = []
    for p in range(pmax + 1):
        for par in (1, -1):
            r = g.modes(p, par)
            r["thin"] = None if p < 2 else p * p * (p * p - 1) * (1 if par < 0 else (p * p - 1) / (p * p + 1)) * B / (t.E * g.R0 ** 4)
            rows.append(r)
    r = dict(n=n, h=h, s=s, m2=m2, B=B, E_line=t.E, E=g.E, R=g.R, R_thin=g.R0, newton_steps=g.steps, force=g.force, nodes=g.N, rows=rows)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1], int(sys.argv[2]), *(float(x) for x in sys.argv[3:]))
    print({k: v for k, v in r.items() if k != "rows"})
    for x in r["rows"]:
        print(x["p"], x["par"], ["%.3e" % v for v in x["omega2"]], "thin", x["thin"], "ratio", None if x["thin"] is None else round(x["omega2"][0] / x["thin"], 4), "gauss %.1e leak %.1e herm %.0e" % (x["gauss"][0], x["gauge_leak"], x["hermitian"]))
