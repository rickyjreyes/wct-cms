"""A healthy relativistic action whose confined phase wave forms stable thin rings.

L = -|D phi|^2 - F^2/4 - |d sigma|^2 - V - (s/2) |d sigma ^ d sigma*|^2,
V = lp/4 (|phi|^2 - 1)^2 + ls/4 |sigma|^2 (|sigma|^2 - 2 es) + g |phi|^2 |sigma|^2.
Second order in time, positive energy, one vacuum (|phi| = 1, sigma = 0). The wave sigma = Y(r) exp(i(k z - w t)) is confined to a vortex line of phi.
The last term (s >= 0) is the relativistic stand-in for the curvature term: it charges a cost for winding times a change of amplitude, stays second order
in time and adds positive energy. On sigma = Y exp(i theta) it is -s k2 (d Y^2/dr)^2 with k2 = w^2 - k^2.
Known type for s = 0: superconducting strings (Witten 1985) and their loops (Davis and Shellard 1988).
"""
import numpy as np
import scipy.linalg as la
from loop_worldsheet import in_plane

SETS = {"D": dict(lp=1.0, ls=6.0, es=.4, g=1.5, e=1.0), "B": dict(lp=1.5, ls=20.0, es=.25, g=3.0, e=1.0), "C": dict(lp=3.0, ls=36.0, es=.25, g=5.0, e=1.0)}


def healthy(c):
    return dict(mass2=c["g"] - c["ls"] * c["es"] / 2, barrier=c["lp"] / 4 - c["ls"] * c["es"] ** 2 / 4)


class Line:
    def __init__(self, c, k2, L=16.0, n=320, start=None):
        self.c, self.k2 = c, k2
        h = L / n
        r = self.r = h * (np.arange(n) + .5)
        rh = h * np.arange(1, n)                       # interior edges
        self.h, self.n = h, n
        self.W = 2 * np.pi * h
        Dx = np.zeros((n, n))                          # gradient energy of X, Y with X(L) = 1, Y(L) = 0
        for i, e in enumerate(rh):
            Dx[i, i] += e; Dx[i + 1, i + 1] += e; Dx[i, i + 1] -= e; Dx[i + 1, i] -= e
        Dx[-1, -1] += 2 * L
        self.D = Dx / h ** 2 * self.W
        A = np.zeros((n, n))                           # (a')^2 / 2 e^2 r with a(0) = 1, a(L) = 0
        for i, e in enumerate(rh):
            u = 1 / e
            A[i, i] += u; A[i + 1, i + 1] += u; A[i, i + 1] -= u; A[i + 1, i] -= u
        A[0, 0] += 2 / (h / 4); A[-1, -1] += 2 / L
        self.A = A / h ** 2 * self.W / (2 * c["e"] ** 2)
        self.sx = np.zeros(n); self.sx[-1] = 2 * L / h ** 2 * self.W
        self.sa = np.zeros(n); self.sa[0] = 2 / (h / 4) / h ** 2 * self.W / (2 * c["e"] ** 2)
        self.cx = 2 * L / h ** 2 * self.W; self.ca = self.sa[0]
        if start is None:
            start = np.r_[np.tanh(r), 1 / np.cosh(r), .9 * np.sqrt(c["es"]) / np.cosh(r / 1.5)]
        self.u = start.copy()
        self.solve()

    def skyrme(self, Y, k2, order):
        """-k2 s int (d Y^2/dr)^2 and its derivatives."""
        s, h, w = self.c.get("s", 0.), self.h, self.W * self.h * np.arange(1, self.n) / self.h ** 2
        j = np.diff(Y ** 2)
        if order == 0:
            return -k2 * s * np.sum(w * j * j)
        g = -k2 * s * 2 * w * j                        # dE/dj
        if order == 1:
            G = np.zeros(self.n)
            G[1:] += g * 2 * Y[1:]
            G[:-1] -= g * 2 * Y[:-1]
            return G
        H, i, c = np.zeros((self.n, self.n)), np.arange(self.n - 1), -k2 * s * 2 * w
        H[i + 1, i + 1] += c * 4 * Y[1:] ** 2 + 2 * g
        H[i, i] += c * 4 * Y[:-1] ** 2 - 2 * g
        H[i, i + 1] -= c * 4 * Y[1:] * Y[:-1]
        H[i + 1, i] -= c * 4 * Y[1:] * Y[:-1]
        return H

    def parts(self, u):
        n = self.n
        return u[:n], u[n:2 * n], u[2 * n:]

    def energy(self, u, k2):
        X, a, Y = self.parts(u); c = self.c
        V = c["lp"] / 4 * (X ** 2 - 1) ** 2 + c["ls"] / 4 * Y ** 2 * (Y ** 2 - 2 * c["es"]) + c["g"] * X ** 2 * Y ** 2
        return X @ self.D @ X - 2 * self.sx @ X + self.cx + a @ self.A @ a - 2 * self.sa @ a + self.ca + Y @ self.D @ Y + \
            self.W * np.sum(self.r * (X ** 2 * a ** 2 / self.r ** 2 + V - k2 * Y ** 2)) + self.skyrme(Y, k2, 0)

    def grad(self, u, k2):
        X, a, Y = self.parts(u); c, w, r = self.c, self.W * self.r, self.r
        gx = 2 * (self.D @ X - self.sx) + w * (2 * X * a ** 2 / r ** 2 + c["lp"] * X * (X ** 2 - 1) + 2 * c["g"] * X * Y ** 2)
        ga = 2 * (self.A @ a - self.sa) + w * 2 * X ** 2 * a / r ** 2
        gy = 2 * self.D @ Y + w * (c["ls"] * Y * (Y ** 2 - c["es"]) + 2 * c["g"] * X ** 2 * Y - 2 * k2 * Y) + self.skyrme(Y, k2, 1)
        return np.r_[gx, ga, gy]

    def hess(self, u, k2):
        X, a, Y = self.parts(u); c, w, r, n = self.c, self.W * self.r, self.r, self.n
        H = np.zeros((3 * n, 3 * n)); i = np.arange(n)
        H[:n, :n] = 2 * self.D; H[n:2 * n, n:2 * n] = 2 * self.A; H[2 * n:, 2 * n:] = 2 * self.D
        H[i, i] += w * (2 * a ** 2 / r ** 2 + c["lp"] * (3 * X ** 2 - 1) + 2 * c["g"] * Y ** 2)
        H[n + i, n + i] += w * 2 * X ** 2 / r ** 2
        H[2 * n + i, 2 * n + i] += w * (c["ls"] * (3 * Y ** 2 - c["es"]) + 2 * c["g"] * X ** 2 - 2 * k2)
        H[2 * n:, 2 * n:] += self.skyrme(Y, k2, 2)
        for p, q, v in ((0, n, 4 * X * a / r ** 2), (0, 2 * n, 4 * c["g"] * X * Y)):
            H[p + i, q + i] += w * v; H[q + i, p + i] += w * v
        return H

    def solve(self):
        for _ in range(200):
            g, H = self.grad(self.u, self.k2), self.hess(self.u, self.k2)
            M = np.tile(self.W * self.r, 3)
            for shift in (0, .5, 2, 8, 40, 200, 1000):   # descend only
                try:
                    f = la.cho_factor(H + np.diag(shift * M))
                except la.LinAlgError:
                    continue
                d = -la.cho_solve(f, g)
                d *= min(1, .3 / np.abs(d).max())
                if self.energy(self.u + d, self.k2) <= self.energy(self.u, self.k2) + 1e-10:
                    break
            self.u = self.u + d
            if np.abs(d).max() < 1e-10:
                break
        self.E = self.energy(self.u, self.k2)
        Y = self.parts(self.u)[2]
        self.N = self.W * np.sum(self.r * Y ** 2)
        self.K = self.N - self.skyrme(Y, 1., 0)        # -dE/dk2
        M = np.tile(self.W * self.r, 3)
        self.low = la.eigh(self.hess(self.u, self.k2) / np.sqrt(np.outer(M, M)), eigvals_only=True, subset_by_index=[0, 0])[0] / 2


def scan(c, k2s, n=320):
    rows, u = [], None
    k2s = [float(k) if abs(k) > 1e-9 else 1e-6 for k in k2s]           # the current changes type at zero; step just past it
    k0 = min(k2s, key=abs)
    order = sorted([k for k in k2s if k >= k0]), sorted([k for k in k2s if k < k0], reverse=True)
    for part in order:
        u = None
        for k2 in part:
            s = Line(c, k2, n=n, start=u)
            if s.K < 1e-3:
                break
            u = s.u
            dk = 1e-3
            K1 = (Line(c, k2 + dk, n=n, start=u).K - Line(c, k2 - dk, n=n, start=u).K) / (2 * dk)
            rows.append(dict(k2=k2, E=s.E, K=s.K, K1=K1, low=s.low, core=float(s.parts(s.u)[2][0])))
    return sorted(rows, key=lambda r: r["k2"])


def ring_from(row):
    """Thin-ring equilibrium: P = k2 K - E, T_phiphi = P + 2 K q^2 = 0."""
    x, K, K1 = row["k2"], row["K"], row["K1"]
    P = x * K - (row["E"] + x * K)                      # E already holds -k2 K, so P = -E
    q2 = -P / (2 * K)
    w2 = x + q2
    U, T = (-P + 2 * x * K, -P) if x > 0 else (-P, -P + 2 * x * K)
    cL2 = K / (K + 2 * x * K1) if x > 0 else (K + 2 * x * K1) / K
    return dict(q=np.sqrt(q2), w=np.sqrt(w2) if w2 > 0 else np.nan, U=U, T=T, cE2=T / U, cL2=cL2, k1=K1 / K)


def growth(r, pmax=40):
    """Largest growth rate times R over in-plane modes 2..pmax. Out-of-plane modes are always real in the thin limit."""
    return max(np.abs(in_plane(p, r["w"], r["q"], 1.0, r["k1"]).imag).max() for p in range(2, pmax + 1))


def table(name, k2s, n=320):
    """Rings of one action. Stable means: the line is a local minimum, both wave speeds are real and no mode of the thin ring grows."""
    c, rows = SETS[name], []
    for r in scan(c, k2s, n):
        q = ring_from(r)
        if not np.isfinite(q["w"]):
            continue
        g = growth(q)
        beta = q["w"] / q["q"]
        rows.append({k: float(v) for k, v in dict(**r, **q, growth=g, spin_ratio=beta ** 2 / (1 + beta ** 2), stable=bool(r["low"] > 0 and q["cL2"] > 0 and q["cE2"] > 0 and g < 1e-6)).items()})
    return dict(name=name, action=c, vacuum=healthy(c), rows=rows)


if __name__ == "__main__":
    import json
    import sys
    name, out = sys.argv[1:3]
    t = table(name, np.linspace(*(float(v) for v in sys.argv[3:5]), int(sys.argv[5])))
    with open(out, "w") as f:
        f.write(json.dumps(t, indent=1) + "\n")
    for r in t["rows"]:
        print({k: round(r[k], 4) for k in ("k2", "E", "K", "core", "low", "w", "q", "cE2", "cL2", "growth", "spin_ratio", "stable")})
