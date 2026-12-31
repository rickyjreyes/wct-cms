"""Which time law?  The kinetic term is a metric on field space, so its curvature decides what a change of variables can do.

General conservative law, second order at most, with the phase symmetry (rho = |u|^2, u = sqrt(rho) exp(i theta)):
  L = Zr(rho) (sqrt(rho)_t)^2 + Zt(rho) rho theta_t^2 - g(rho) rho theta_t - F[u].
symbolic()       curvature, canonical structure, carrier dispersion and long-wave stability
tube_numbers()   the constants of the straight tube that fix the thin-ring spectrum for any Zr, Zt
ring_check()     the same, from the full ring, for two metrics
universal_c()    rest energy against inertia for the ring and for the spherical states
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la
import sympy as sy

ROOT = Path(__file__).resolve().parents[2]
sys.path += [str(ROOT / "experiments/wct_closure"), str(ROOT / "experiments/wct_spectrum")]
from filament import Section, ring  # noqa: E402
from ladder import Ball  # noqa: E402

def symbolic():
    r, d, A, b, h, q, w, rho, tau, k = sy.symbols("r d A b h q w rho tau k", positive=True)
    gr, gt = sy.Function("G")(r), sy.Function("S")(r)
    gauss = lambda a, c: sy.simplify(-sy.diff(sy.diff(c, r) / a, r) / (a * c))   # metric a^2 dr^2 + c^2 dtheta^2
    Z = 1 + d * r ** 2
    out = dict(flat=gauss(sy.Integer(1), r), example=sy.simplify(gauss(sy.sqrt(Z), sy.sqrt(Z) * r) + 2 * d / Z ** 3))
    # any metric with Zr = 1 after the change of amplitude s(r) = int sqrt(Zr) dr keeps its circumference S(s): curvature -S''/S
    out["unit radial"] = sy.simplify(gauss(sy.Integer(1), gt) + sy.diff(gt, r, 2) / gt)
    # canonical structure in x + i y at one point, first-order part g, second-order part tau
    x, y, xt, yt, g = sy.symbols("x y xt yt g", real=True)
    L = tau * (xt ** 2 + yt ** 2) + g * (y * xt - x * yt) / 2
    p = [sy.diff(L, v) for v in (xt, yt)]
    H2 = sy.Matrix([[sy.diff(L, a, c) for c in (xt, yt)] for a in (xt, yt)])
    out["hessian"] = H2
    out["energy"] = sy.simplify(p[0] * xt + p[1] * yt - L)
    out["constraint bracket"] = sy.simplify(sy.diff(g * y / 2, y) - sy.diff(-g * x / 2, x))      # {px - gy/2, py + gx/2} at tau = 0
    # uniform wave of density rho and squared wavenumber q under general Zr, Zt, g
    c = 1 + A / (1 + rho)
    V = rho * (c * q ** 2 - 2 * q + h) + b * rho ** 2 / 2
    out["carrier force"] = sy.simplify(sy.diff(V, rho) - ((1 + A / (1 + rho) ** 2) * q ** 2 - 2 * q + h + b * rho))
    out["bending of the carrier law"] = sy.simplify(sy.diff(V, rho, 3) / q ** 2 - 6 * A / (1 + rho) ** 4)
    return out


def tube_numbers(case="a", metrics=((0, 0), (1, 1), (0, 1), (1, 0), (.1, .1))):
    """Out of plane w^2 = B p^2(p^2-1)/(2 N R^4), in plane w^2 = B p^2(p^2-1)^2/(2 N (p^2+X) R^4), N = int Zr (d_x U)^2, X = q^2 int Zt U^2 / N."""
    t = next(x for x in json.loads((ROOT / "audit/2026-12-26-closure/theory/tubes.json").read_text()) if x["case"] == case)
    A, b, nu, q = t["A"], t["b"], t["nu"], t["q"]
    s = Section(A, b, q=q)
    U, o = s.solve(nu, s.relax(t["mu"]))
    N = len(s.x)
    G = np.zeros((N, len(s.z)))
    G.ravel()[s.keep] = U
    F = (first(N, s.h) @ G).ravel()[s.keep]                           # d_x U
    rows = []
    for dr, dt in metrics:
        NN = s.dot((1 + dr * U ** 2) * F, F)
        X = float(q ** 2 * s.dot((1 + dt * U ** 2) * U, U) / NN)
        rows.append(dict(dr=dr, dt=dt, N=NN, X=X, out_3_2=6 ** .5, in_3_2=(16 * (4 + X) / (9 + X)) ** .5, in_out_2=(3 / (4 + X)) ** .5, in_out_3=(8 / (9 + X)) ** .5))
    E0 = o["E"] - nu * o["M"]                                         # rest energy per length
    return dict(case=case, A=A, b=b, m0sq=-nu, q=q, norm=o["M"], S_old=t["S"], rest_energy=E0, rows=rows,
                c2_out=E0 / (2 * rows[0]["N"]), c2_along=E0 / (2 * q ** 2 * o["M"]))


def first(n, h):
    k = np.arange(n)[:, None] - np.arange(n)[None]
    return np.where(k == 0, 0., (-1.) ** k / np.where(k == 0, 1, k)) / h


def ring_check(n=14, d=1., A=4., b=.1, nu=-.3625, turn=943., lam=11.17):
    """Full ring, metric Zr = Zt = 1 + d rho: lowest bending frequencies and the sign count, which does not move."""
    s, v, o = ring(A, b, n, turn, lam, nu=nu)
    out = {}
    for name, Z in (("0", 1.), ("d", 1 + d * v * v / s.r)):
        for odd in (1, 0):
            for p in (2, 3):
                H = s.second(v, o["nu"], p, odd)
                m = np.sqrt(np.tile(np.broadcast_to(Z, len(v)), 2))
                e = la.eigh(H / np.outer(m, m), eigvals_only=True, subset_by_index=[0, 1])
                out[f"{name} {'out' if odd else 'in'}{p}"] = [float(x) for x in e]
    return dict(n=n, R=float(np.sqrt((v * v * s.r ** 2).sum() / (v @ v))), state={k: float(o[k]) for k in ("E", "M", "nu")}, squares=out)


def ball_numbers(norms=(400., 500., 600., 700., 800.), A=4., b=.1):
    """Rest energy, inertia, and the first Lorentz test beyond c: 2 kappa E0 / I^2 = 1 for a boost-invariant theory."""
    s, rows, w = Ball(A, b, L=60, h=.6), [], None
    N = len(s.r)
    D = first(2 * N, s.h)
    for M in norms:
        w, o = s.solve(s.relax(M) if w is None else w * np.sqrt(M / (w @ w * s.dv)), M)
        nu, u = o["nu"], w / s.r
        du = (D @ np.r_[u[::-1], u])[N:]
        lap = (s.lap(0) @ w) / s.r
        uxx0, uxx2 = lap / 3, 2 / 3 * (lap - 3 * du / s.r)          # d_x^2 u = uxx0 + uxx2 P2
        E0 = o["E"] - nu * o["M"]
        I = float((du ** 2 * s.r ** 2).sum() * s.dv / 3)              # int (d_x u)^2
        kap = 0.
        for l, f in ((0, uxx0), (2, uxx2)):
            H = s.second(w, nu, l)[0]                                 # potential = <y, H y>, source <-2 d_x^2 u, y>
            g = f * s.r
            y = la.solve(H, g, assume_a="sym")
            kap += float(g @ y) * s.dv / (2 * l + 1)
        rows.append(dict(norm=M, m0sq=-nu, E0=float(E0), I=I, c2=float(E0 / (2 * I)), kappa=kap, second=float(2 * kap * E0 / I ** 2)))
    return rows


def lorentz_control():
    """The same two numbers for a spherical state of a Lorentz-invariant action, |u_t|^2 - |grad u|^2 - |u|^2 + |u|^4: c^2 = 1 and 1."""
    s = Ball(0., 0., L=16, h=.08)
    r, N = s.r, len(s.r)
    L0, w = s.lap(0), 3 * r * np.exp(-r)
    G = la.inv(np.eye(N) - L0)
    for _ in range(60):                                               # fixed point with the norm factor of Petviashvili
        f = 2 * w ** 3 / r ** 2
        w = ((w @ (w - L0 @ w)) / (w @ f)) ** 1.5 * (G @ f)
    for _ in range(20):
        R = -L0 @ w + w - 2 * w ** 3 / r ** 2
        d = la.solve(-L0 + np.diag(1 - 6 * w ** 2 / r ** 2), -R)
        w = w + d * min(1, .5 / np.abs(d).max())
        if np.abs(d).max() < 1e-12:
            break
    u = w / r
    du = (first(2 * N, s.h) @ np.r_[u[::-1], u])[N:]
    lap = (L0 @ w) / r
    E0 = float(((du ** 2 + u ** 2 - u ** 4) * r ** 2).sum() * s.dv)
    I = float((du ** 2 * r ** 2).sum() * s.dv / 3)
    kap = 0.
    for l, f in ((0, lap / 3), (2, 2 / 3 * (lap - 3 * du / r))):
        g = f * r
        kap += float(g @ la.solve(-s.lap(l) + np.diag(1 - 6 * u ** 2), g)) * s.dv / (2 * l + 1)
    return dict(axis=float(u[0]), E0=E0, c2=E0 / 2 / I, second=2 * kap * E0 / I ** 2)


def main(out):
    r = dict(tube=[tube_numbers(c) for c in "abc"], ring=ring_check(), balls=ball_numbers(), control=lorentz_control())
    Path(out).write_text(json.dumps(r, indent=1, default=float) + "\n")
    return r


if __name__ == "__main__":
    print(symbolic())
    print(json.dumps(main(sys.argv[1]), indent=1, default=float))
