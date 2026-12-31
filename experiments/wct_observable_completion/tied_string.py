"""A healthy relativistic action with a stable ring at rest.

Two complex fields with |phi|^2 + |sigma|^2 = 1, a gauge field for phi, and the Skyrme term of the sphere they live on:
  L = -|D phi|^2 - |d sigma|^2 - F^2/4 - m2 |sigma|^2 - s x (sum over pairs of the squared area elements).
Second order in time, positive energy, one vacuum (sigma = 0) up to gauge. On the axis of a vortex line of phi |sigma| = 1, so the confined wave
sigma = cos f(r) exp(i (q z - w t)) cannot fade out and its number of turns round a closed line is a topological charge.
With phi = sin f exp(i alpha), sigma = cos f exp(i beta), a = d alpha - A, b = d beta the static energy density is
  |df|^2 + S^2 a^2 + C^2 b^2 + s ( S^2 |df x a|^2 + C^2 |df x b|^2 + S^2 C^2 |a x b|^2 ) + |curl a|^2 / (2 e^2) + m2 C^2,   S = sin f, C = cos f.
Line at rest: a = a(r)/r along the angle, b = q along z. E = 2 pi int r dr [ e + q^2 G ], G = C^2 [ 1 + s ( f'^2 + S^2 a^2/r^2 ) ].
Since r f'^2 + S^2 a^2/r >= 2 f' S |a|, G has a floor and the tension T = E - 2 q^2 K, K = dE/dq^2, must reach zero at some q.

rest()        the wavenumber of zero tension and the longitudinal sound speed there
bending()     B in E/(2 pi R) = E + B/(2 R^2)
hessian(l,k)  second variation of the static energy for exp(i (l t + k z)), all six fluctuating fields; the gauge is fixed by adding (div A)^2/2e^2,
              which can only add positive eigenvalues
"""
import json
import sys

import numpy as np
import scipy.linalg as la
import sympy as sy
from scipy.optimize import brentq


def _build():
    f, r, q, s, m2, e2, a, fr0, ar = sy.symbols("f r q s m2 e2 a fr0 ar")
    F1 = sy.symbols("fr ft fz")
    A1 = sy.symbols("Ar At Az")
    B1 = sy.symbols("br bt bz")
    S2, C2 = sy.sin(f) ** 2, sy.cos(f) ** 2
    sq = lambda v: sum(x * x for x in v)
    cross = lambda u, v: sy.Matrix(u).cross(sy.Matrix(v))
    e = sq(F1) + S2 * sq(A1) + C2 * sq(B1) + s * (S2 * sq(cross(F1, A1)) + C2 * sq(cross(F1, B1)) + S2 * C2 * sq(cross(A1, B1))) + m2 * C2
    flat = {F1[0]: fr0, F1[1]: 0, F1[2]: 0, A1[0]: 0, A1[1]: a / r, A1[2]: 0, B1[0]: 0, B1[1]: 0, B1[2]: q}
    curl = ar ** 2 / (2 * e2 * r ** 2)
    W0 = sy.expand(e.subs(flat) + curl)
    v0, args = (f, fr0, a, ar), (f, fr0, a, ar, r, q, s, m2, e2)
    lam = lambda z: sy.lambdify(args, z, "numpy", cse=True)
    G = C2 * (1 + s * (fr0 ** 2 + S2 * a ** 2 / r ** 2))
    fun = dict(W=lam(W0), G=lam(G), g=[lam(sy.diff(W0, i)) for i in v0], H=[[lam(sy.diff(W0, i, j)) for j in v0] for i in v0],
               zero=sy.simplify(sy.diff(W0, q) - 2 * q * G))
    # fluctuations: f, a_t, a_z, b_t, b_z, d_r f go with cos(l t + k z); d_t f, d_z f, a_r, b_r with sin
    l, k = sy.symbols("l k")
    amp = F, Fr, Y, Yr, Z, Zr, P, Pr, g, gr, h, hr = sy.symbols("F Fr Y Yr Z Zr P Pr g gr h hr")
    S, C = sy.sin(f), sy.cos(f)
    y, yr, z, zr = Y / S, Yr / S - Y * C * fr0 / S ** 2, Z / C, Zr / C + Z * S * fr0 / C ** 2
    cos = {f: F, F1[0]: Fr, A1[1]: l * y / r - g, A1[2]: k * y - h, B1[1]: l * z / r, B1[2]: k * z}
    sin = {F1[1]: -l * F / r, F1[2]: -k * F, A1[0]: yr - P, B1[0]: zr}
    quad = 0
    for group in (cos, sin):                                          # mean of cos^2 or sin^2 is one half
        for i in group:
            for j in group:
                quad += sy.diff(e, i, j).subs(flat) * group[i] * group[j] / 4
    # Second order of smooth (normal) coordinates on the sphere: f moves by S C (y^2 - z^2)/2. On a solution this is a pure boundary term, but it
    # is needed at the core, where the angles alpha and beta are singular coordinates.
    f2 = (C / S * Y ** 2 - S / C * Z ** 2) / 4
    f2r = (C / S * 2 * Y * Yr - fr0 * Y ** 2 / S ** 2 - S / C * 2 * Z * Zr - fr0 * Z ** 2 / C ** 2) / 4
    quad += sy.diff(e, f).subs(flat) * f2 + sy.diff(e, F1[0]).subs(flat) * f2r
    gauge = ((k * g - l * h / r) ** 2 + (k * P - hr) ** 2 + (gr + g / r - l * P / r) ** 2 + (Pr + P / r - l * g / r - k * h) ** 2) / (4 * e2)
    lam2 = lambda z: sy.lambdify((*args, l, k), z, "numpy", cse=True)
    fun["Q"] = [[lam2(sy.diff(quad + gauge, i, j)) for j in amp] for i in amp]
    # source of the curvature response: d/d(kappa) of (1 + kappa r cos t)( e_without_wave + q^2 G/(1 + kappa r cos t)^2 )
    D = e - 2 * sy.expand(e - e.subs({x: 0 for x in B1}))
    lin = sum(sy.diff(D, i).subs(flat) * cos[i].subs({l: 1, k: 0}) for i in cos) + ar / (e2 * r) * (-(gr + g / r - P / r))
    fun["S"] = [lam(sy.diff(lin * r / 2, i)) for i in amp]
    return fun


_FUN = {}


def fun():
    if not _FUN:
        _FUN.update(_build())
    return _FUN


class Tied:
    def __init__(self, q, m2=.1, s=1., e2=1., L=16., n=300, start=None):
        self.q, self.q2, self.s, self.m2, self.e2, self.n, self.L = q, q * q, s, m2, e2, n, L
        t = np.linspace(0, 1, n + 1)
        self.x = L * np.sinh(5 * t) / np.sinh(5)                      # nodes, fine near the axis
        self.h = np.diff(self.x)
        self.r = (self.x[1:] + self.x[:-1]) / 2
        i = np.arange(n)
        self.D, self.M = np.zeros((n, n + 1)), np.zeros((n, n + 1))
        self.D[i, i], self.D[i, i + 1], self.M[i, i], self.M[i, i + 1] = -1 / self.h, 1 / self.h, .5, .5
        self.w = 2 * np.pi * self.r * self.h
        f = np.pi / 2 * np.tanh(self.x / .7) if start is None else start[0]
        a = np.exp(-self.x) if start is None else start[1]
        f, a = f.copy(), a.copy()
        f[0], f[-1], a[0], a[-1] = 0, np.pi / 2, 1, 0
        free = slice(1, n)
        for it in range(300):
            v, p = self.at(f, a)
            E = float(self.w @ fun()["W"](*v, *p))
            g = [self.w * np.broadcast_to(k(*v, *p), n) for k in fun()["g"]]
            H = [[self.w * np.broadcast_to(k(*v, *p), n) for k in row] for row in fun()["H"]]
            B = (self.M[:, free], self.D[:, free])
            G = np.r_[B[0].T @ g[0] + B[1].T @ g[1], B[0].T @ g[2] + B[1].T @ g[3]]
            blk = lambda a0, b0: sum(B[i].T @ (H[a0 + i][b0 + j][:, None] * B[j]) for i in (0, 1) for j in (0, 1))
            HH = np.block([[blk(0, 0), blk(0, 2)], [blk(2, 0), blk(2, 2)]])
            m = np.tile(np.r_[self.w[0], self.w][free], 2)
            ok = False
            for sh in (0, .3, 3, 30, 300, 3e3, 3e4):
                try:
                    cf = la.cho_factor(HH + np.diag(sh * m))
                except la.LinAlgError:
                    continue
                d = -la.cho_solve(cf, G)
                d *= min(1, .2 / np.abs(d).max())
                f1, a1 = f.copy(), a.copy()
                f1[free] += d[:n - 1]; a1[free] += d[n - 1:]
                v1, _ = self.at(f1, a1)
                if float(self.w @ fun()["W"](*v1, *p)) <= E + 1e-10:
                    ok = True
                    break
            if not ok:
                break
            f, a = f1, a1
            if np.abs(d).max() < 1e-10:
                break
        self.f, self.a, self.steps, self.last = f, a, it, float(np.abs(d).max())
        v, p = self.at(f, a)
        self.E, self.K = float(self.w @ fun()["W"](*v, *p)), float(self.w @ fun()["G"](*v, *p))
        self.T = self.E - 2 * self.q2 * self.K

    def at(self, f, a):
        return (self.M @ f, self.D @ f, self.M @ a, self.D @ a), (self.r, self.q, self.s, self.m2, self.e2)

    def rows(self, l):
        """Values and slopes of the six fields at the midpoints. Matter fields vanish at the outer edge; the gauge field is free there.
        On the axis a smooth field needs: Z = h = 0 unless l = 0; F, Y, P, g = 0 unless l = 1, where F = -Y and P = g."""
        n, blocks, start = self.n, [], 0
        size = [n, n, n, n + 1, n + 1, n + 1]
        N = sum(size)
        for c in size:
            for X in (self.M, self.D):
                A = np.zeros((n, N))
                A[:, start:start + c] = X[:, :c]
                blocks.append(A)
            start += c
        ww = np.r_[self.w[0], (self.w[1:] + self.w[:-1]) / 2, self.w[-1]]
        m = np.concatenate([ww[:c] for c in size])
        o = np.cumsum([0, *size])[:6]                                 # axis nodes of F, Y, Z, P, g, h
        P, drop = np.eye(N), []
        if l == 1:
            P[o[1], o[0]], P[o[4], o[3]] = -1, 1
            m[o[0]] *= 2; m[o[3]] *= 2
            drop = [o[1], o[2], o[4], o[5]]
        elif l == 0:
            drop = [o[0], o[1], o[3], o[4]]
        else:
            drop = list(o)
        keep = np.setdiff1d(np.arange(N), drop)
        return [A @ P[:, keep] for A in blocks], m[keep]

    def hessian(self, l, k):
        v, p = self.at(self.f, self.a)
        rows, m = self.rows(l)
        H = 0
        for i, row in enumerate(fun()["Q"]):
            H = H + rows[i].T @ sum((self.w * np.broadcast_to(c(*v, *p, l, k), self.n))[:, None] * rows[j] for j, c in enumerate(row))
        return (H + H.T) / 2, m

    def lowest(self, l, k, many=2):
        H, m = self.hessian(l, k)
        return la.eigh(H / np.sqrt(np.outer(m, m)), eigvals_only=True, subset_by_index=[0, many - 1])

    def bending(self):
        """B = 2 [ q^2 int x^2 G + min_y ( 1/2 <y, H y> + <S, y> ) ] at T = 0."""
        v, p = self.at(self.f, self.a)
        rows, m = self.rows(1)
        H, _ = self.hessian(1, 0)
        g = sum(rows[i].T @ (self.w * np.broadcast_to(c(*v, *p), self.n)) for i, c in enumerate(fun()["S"]))
        ev, V = la.eigh(H / np.sqrt(np.outer(m, m)))
        b = V.T @ (g / np.sqrt(m))
        j = int(np.argmin(abs(ev)))                                   # the shift of the line
        keep = np.arange(len(ev)) != j
        second = -.5 * float(np.sum(b[keep] ** 2 / ev[keep]))
        first = self.q2 / 2 * float(self.w @ (self.r ** 2 * fun()["G"](*v, *p)))
        return dict(B=2 * (first + second), stiff=2 * first, soft=2 * second, zero=float(ev[j]), least=float(ev[keep].min()), solvability=float(abs(b[j]) / la.norm(b)))


def rest(lo, hi, **k):
    """Wavenumber of zero tension and the sound speed there."""
    u = [None]

    def T(q):
        t = Tied(q, start=u[0], **k)
        u[0] = (t.f, t.a)
        return t.T
    q = brentq(T, lo, hi, xtol=1e-10)
    t = Tied(q, start=u[0], **k)
    d = 1e-3
    K1 = (Tied(q + d, start=u[0], **k).K - Tied(q - d, start=u[0], **k).K) / (2 * d) / (2 * q)
    return t, 1 + 2 * q * q * K1 / t.K


def stability(t, ls=range(5), ks=(0., .1, .2, .4, .7, 1., 1.5, 2., 3.)):
    """Lowest eigenvalue for each (l, k); k in units of q. l = 1, k = 0 is the shift of the line."""
    return {str(l): [[k, float(t.lowest(l, k * t.q, 1)[0])] for k in ks] for l in ls}


def main(out, s=1., m2=.1, e2=1., n=200, lo=1.3, hi=1.7):
    t, c = rest(lo, hi, s=s, m2=m2, e2=e2, n=n)
    r = dict(s=s, m2=m2, e2=e2, n=n, q=t.q, E=t.E, T=t.T, sound2=c, bending=t.bending(), lowest=stability(t), energy_identity=str(fun()["zero"]))
    with open(out, "w") as f:
        f.write(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1], *(float(x) for x in sys.argv[2:5]), int(sys.argv[5]), *(float(x) for x in sys.argv[6:8]))))
