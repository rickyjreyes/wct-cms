"""Spherical states: what depends on the time law, what does not, and what a relativistic theory adds.

bare(M)       spherical states of the closure functional under the metrics Z = 1 + d rho: lowest frequencies for l = 0..3
kick(M)       nonlinear radial evolution of such a state after a kick, with energy control
droplet(w)    charged droplet u = f(r) exp(-i w t) of |u_t|^2 - |grad u|^2 - (rho - rho^2 + b rho^3), b = 0.3: isotropic inertia by symmetry,
              surface modes against w_l^2 = l(l-1)(l+2) (M - Q dM/dQ)/(M R^2), the law of a liquid drop with relativistic inertia
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la

ROOT = Path(__file__).resolve().parents[2]
sys.path += [str(ROOT / "experiments/wct_closure"), str(ROOT / "experiments/wct_spectrum")]
from ladder import Ball, low  # noqa: E402


def bare(norms=(400., 600., 800.), ds=(0., 1.), A=4., b=.1):
    s, rows, w = Ball(A, b, L=60, h=.6), [], None
    for M in norms:
        w, o = s.solve(s.relax(M) if w is None else w * np.sqrt(M / (w @ w * s.dv)), M)
        u2 = (w / s.r) ** 2
        for d in ds:
            z = np.sqrt(1 + d * u2)
            f = {}
            for l in range(4):
                for name, H in zip(("amplitude", "phase"), s.second(w, o["nu"], l)):
                    e = float(low(H / np.outer(z, z))[0])
                    f[f"{name}{l}"] = np.sign(e) * abs(e) ** .5
            rows.append(dict(norm=M, d=d, gap=float((-o["nu"] - 1 / (1 + A)) ** .5), **{k: float(v) for k, v in f.items()},
                             ratio_a2_p1=float(f["amplitude2"] / f["phase1"]), ratio_a3_a2=float(f["amplitude3"] / f["amplitude2"])))
    return rows


def kick(M=600., size=.02, T=300., L=120., h=.6, A=4., b=.1):
    """u_tt = -(G - nu u) from u0 (1 + size), at rest. Leapfrog on the odd grid; waves leave the state and meet the far wall late."""
    s0 = Ball(A, b, L=60, h=h)
    w, o = s0.solve(s0.relax(M), M)
    s = Ball(A, b, L=L, h=h)
    w = np.r_[w, np.zeros(len(s.r) - len(w))]
    w, o = s.solve(w, nu=o["nu"])
    nu, lap = o["nu"], s.lap(0)
    dt = .8 * 2 / np.sqrt((1 + A) * (np.pi / h) ** 4)
    x, v = w * (1 + size), 0 * w
    force = lambda x: -(s.slope(x, lap)[1] - nu * x)
    en = lambda x, v: s.slope(x, lap)[0] - nu * float(x @ x) * s.dv + float(v @ v) * s.dv
    e0, base, rec, f = en(x, v), en(w, 0 * w), [], force(x)
    n = int(T / dt)
    for i in range(n):
        v += dt / 2 * f
        x += dt * v
        f = force(x)
        v += dt / 2 * f
        if i % 20 == 0:
            rec.append((i * dt, x[0] / s.r[0], float(x[:60] @ x[:60]) * s.dv))
    rec = np.array(rec)
    c = rec[:, 2]
    return dict(M=M, size=size, T=T, energy_added=float(e0 - base), energy_drift=float(abs(en(x, v) - e0) / abs(e0 - base)), norm_inside=[float(c.min()), float(c.max()), float(c[-1])],
                centre=[float(rec[:, 1].min()), float(rec[:, 1].max())], start=float(w[0] / s.r[0]))


def droplet(w, b=.3, L=None, h=.25, ls=(2, 3, 4)):
    """Radial Newton solution and the odd-frequency pencil (A - S s - s^2) x = 0 for each l."""
    m = np.sqrt(1 - w * w)
    r0 = 1 / (2 * b)                                                  # density inside; surface tension sqrt(b) r0^2 / 2 against the excess pressure
    R = np.sqrt(b) * r0 / (w * w - (1 - 1 / (4 * b)))
    L = L or R + 14 / m
    s = Ball(0., 0., L=L, h=h)
    r, N = s.r, len(s.r)
    V1, V2 = lambda q: 1 - 2 * q + 3 * b * q * q, lambda q: -2 + 6 * b * q
    u = np.sqrt(r0) / np.sqrt(1 + np.exp(np.clip(2 * m * (r - R), -50, 300)))
    y, L0 = u * r, s.lap(0)
    for it in range(80):
        q = (y / r) ** 2
        res = -L0 @ y + (V1(q) - w * w) * y
        d = la.solve(-L0 + np.diag(V1(q) + 2 * q * V2(q) - w * w), -res)
        y = y + d * min(1, .2 / np.abs(d).max())
        if np.abs(d).max() < 1e-11:
            break
    q = (y / r) ** 2
    grad = float(y @ (-L0 @ y)) * s.dv
    I = lambda z: float((z * r * r).sum()) * s.dv
    Q = 2 * w * I(q)
    E = grad + I(q - q * q + b * q ** 3) + w * w * I(q)
    R2 = 5 / 3 * I(q * r * r) / I(q)
    out = dict(w=w, E=E, Q=Q, R=R2 ** .5, inertia_over_E=float((2 / 3 * grad + Q * w) / E), surface=3 * (E - Q * w), residual=float(np.abs(res).max()), centre=float(y[0] / r[0]), modes=[])
    for l in ls:
        A = -s.lap(l)
        a, c = V1(q) + q * V2(q) - w * w, q * V2(q)
        H = np.block([[A + np.diag(a), np.diag(c)], [np.diag(c), A + np.diag(a)]])
        S = np.r_[np.full(N, 2 * w), np.full(N, -2 * w)]
        P = np.block([[np.zeros((2 * N, 2 * N)), np.eye(2 * N)], [H, -np.diag(S)]])
        ev = la.eigvals(P)
        ev = ev[(abs(ev.imag) < 1e-6) & (ev.real > 1e-4)].real
        out["modes"].append(dict(l=l, field=float(ev.min()), drop=float(np.sqrt(l * (l - 1) * (l + 2) * (E - Q * w) / (E * R2)))))
    out["ratio_3_2"] = out["modes"][1]["field"] / out["modes"][0]["field"]
    return out


def main(out, part):
    if part == "bare":
        r = dict(bare=bare(), kicks=[kick(400.), kick(600.), kick(600., .1)])
    else:
        r = droplet(float(part))
    with open(out, "w") as f:
        f.write(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[2], sys.argv[1]), indent=None))
