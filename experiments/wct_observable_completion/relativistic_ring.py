"""Closed wave rings in Lorentz-invariant field theories.

Field action  L = |psi_t|^2 - |grad psi|^2 - V(rho),  V = rho - rho^2 + b rho^3,  c = 1, vacuum mass 1.
State         psi = f(r,z) exp(i(n phi - w t)).
Nothing about inertia is assumed: the kinetic term is the one Lorentz invariance fixes.

static(n, ...)      ring at rest (w = 0, b = 0). The vacuum of this model is unstable; it is used only to check the static relations in the full field.
turning(n, k2, ...) ring with charge, V >= 0 with the empty state the only zero. These single-field rings are unstable (complex in-plane modes).
modes(...)          small vibrations of the full field with p waves round the ring, both parities.
"""
import json
import sys

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.integrate import solve_bvp, solve_ivp


def V1(s, b):
    return 1 - 2 * s + 3 * b * s * s


def V2(s, b):
    return -2 + 6 * b * s


def V0(s, b):
    return s - s * s + b * s ** 3


def shoot(m2, k2, b, L):
    """Value on the axis of the nodeless tube, by bisection between falling through zero and turning back."""
    def run(a):
        cross = lambda x, y: y[0]
        turn = lambda x, y: y[1] - 1e-13 * (x < 1e-3)
        cross.terminal = turn.terminal = True
        cross.direction, turn.direction = -1, 1
        s = solve_ivp(lambda x, y: [y[1], -y[1] / x + (V1(y[0] ** 2, b) - k2) * y[0]], (1e-4, L), [a, 0.], events=(cross, turn), rtol=1e-11, atol=1e-13)
        return 1 if len(s.t_events[0]) else -1
    # start inside the range where the force points to larger x, above the zero of V' - k2
    if b == 0:
        lo, hi = np.sqrt(m2 / 2) * 1.0001, 6 * np.sqrt(m2)
    else:
        d = np.sqrt(1 - 3 * b * m2)
        lo, hi = np.sqrt((1 - d) / (3 * b)) * 1.0001, np.sqrt((1 + d) / (3 * b)) * (1 - 1e-12)
    for _ in range(70):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if run(m) > 0 else (m, hi)
    return (lo + hi) / 2


def tube(k2, b=0.0, L=None):
    """Straight tube: -f'' - f'/x + (V' - k2) f = 0 with k2 = w^2 - q^2. Returns x, f and the plane integrals."""
    m2 = 1 - k2
    m = np.sqrt(m2)
    a = shoot(m2, k2, b, 60 / m)
    s = solve_ivp(lambda x, y: [y[1], -y[1] / x + (V1(y[0] ** 2, b) - k2) * y[0]], (1e-4, 60 / m), [a, 0.], dense_output=True, rtol=1e-11, atol=1e-13)
    # keep the part that is still decaying, then use the exact tail
    x0 = np.linspace(1e-3, s.t[-1], 4000)
    y0 = s.sol(x0)
    cut = x0[np.argmax((y0[0] < 1e-3 * a) | (y0[1] > 0))]
    x = np.linspace(1e-4, cut, 400)
    y = s.sol(x)
    tail = np.linspace(cut, cut + 14 / m, 200)[1:]
    K = y[0, -1] * np.sqrt(cut / tail) * np.exp(-m * (tail - cut))
    grid, guess = np.r_[x, tail], np.vstack([np.r_[y[0], K], np.r_[y[1], -m * K]])
    s = solve_bvp(lambda x, y: np.vstack([y[1], -y[1] / x + (V1(y[0] ** 2, b) - k2) * y[0]]),
                  lambda p, q: np.array([p[1], q[1] + (m + .5 / grid[-1]) * q[0]]), grid, guess, tol=1e-6, max_nodes=100000)
    if not s.success or s.y[0, 0] < .5 * a:
        raise RuntimeError(f"no tube: {s.message} {s.y[0, 0]} {a}")
    x = np.linspace(1e-4, grid[-1], 20001)
    f, fp = s.sol(x)
    w = 2 * np.pi * x
    I = lambda y: float(np.trapezoid(y * w, x))
    return dict(x=x, f=f, fp=fp, N=I(f * f), G=I(fp ** 2), W=I(V0(f * f, b)), X2=I(f * f * x * x) / 2, k2=k2, b=b)


def bending(t, q2, w2):
    """Second order of the ring energy in 1/R at fixed winding and frequency: E/2piR = e + B/2R^2.
    f -> f + (1/R) g(x) cos(theta); the source is -(f' + 2 q^2 x f) cos(theta). Needs zero tension."""
    x, f, fp, b = t["x"][1:], t["f"][1:], t["fp"][1:], t["b"]
    s = f * f
    U = V1(s, b) + 2 * s * V2(s, b) - t["k2"]
    n, h = len(x), x[1] - x[0]
    A = sp.diags([(-1 / h ** 2 + .5 / (h * x))[1:], 2 / h ** 2 + 1 / x ** 2 + U, (-1 / h ** 2 - .5 / (h * x))[:-1]], [-1, 0, 1]).tocsc()
    src = fp + 2 * q2 * x * f
    # the shift f' is a zero mode; border it
    w = x * fp
    M = sp.bmat([[A, sp.csc_matrix(fp[:, None])], [sp.csc_matrix(w[None, :]), None]]).tocsc()
    g = sla.spsolve(M, np.r_[src, 0])
    lag, g = g[-1], g[:-1]
    B = 2 * (q2 * t["X2"] - np.pi * np.sum(src * g * x) * h)
    return B, abs(lag)


def sinc(n, h):
    """First and second derivative of band-limited functions on a uniform grid."""
    k = np.arange(n)[:, None] - np.arange(n)[None, :]
    s = np.where(k % 2 == 0, 1., -1.)
    with np.errstate(divide="ignore"):
        d1 = np.where(k == 0, 0, s / np.where(k == 0, 1, k)) / h
        d2 = np.where(k == 0, -np.pi ** 2 / 3, -2 * s / np.where(k == 0, 1, k) ** 2) / h ** 2
    return d1, d2


class Grid:
    """Box |r - R|, |z| < half around the tube, band-limited differences, fields even or odd in z."""

    def __init__(self, R, half, h):
        n = int(round(half / h))
        self.h, self.shape = h, (2 * n, n)
        self.r = R + h * (np.arange(2 * n) - n + .5)
        if self.r[0] < h:
            raise ValueError("the box reaches the axis")
        self.z = h * (np.arange(n) + .5)
        self.rr, self.zz = np.meshgrid(self.r, self.z, indexing="ij")
        self.w = (4 * np.pi * self.rr * h * h).ravel()
        self.R1, R2 = sinc(2 * n, h)
        self.base = R2 + self.R1 / self.r[:, None]
        Z1, Z2 = sinc(2 * n, h)
        self.Z1 = {s: Z1[n:, n:] + s * Z1[n:, :n][:, ::-1] for s in (1, -1)}
        self.Z2 = {s: Z2[n:, n:] + s * Z2[n:, :n][:, ::-1] for s in (1, -1)}

    def lap(self, m, par):
        """Laplacian on exp(i m phi) times a function of z parity par."""
        nr, nz = self.shape
        return np.kron(self.base - np.diag(m * m / self.r ** 2), np.eye(nz)) + np.kron(np.eye(nr), self.Z2[par])


def ring(n, w, b, R, half, h, tol=1e-11):
    """Ring of free radius by Newton iteration from the straight tube."""
    g = Grid(R, half, h)
    t = tube(w * w - (n / R) ** 2, b)
    f = np.interp(np.hypot(g.rr - R, g.zz), t["x"], t["f"], right=0).ravel()
    L = g.lap(n, 1)
    for _ in range(40):
        s = f * f
        res = -L @ f + (V1(s, b) - w * w) * f
        d = np.linalg.solve(-L + np.diag(V1(s, b) + 2 * s * V2(s, b) - w * w), -res)
        f = f + d * min(1, .3 / np.abs(d).max())
        if np.abs(d).max() < tol:
            break
    s, r = f * f, g.rr.ravel()
    F = f.reshape(g.shape)
    dr, dz = (g.R1 @ F).ravel(), (F @ g.Z1[1].T).ravel()
    I = lambda y: float(np.sum(y * g.w))
    wind = I(n * n * s / r ** 2)
    Q = 2 * w * I(s)
    out = dict(n=n, w=w, b=b, R=float(np.sqrt(I(s * r * r) / I(s))), E=I(dr ** 2 + dz ** 2) + wind + I(V0(s, b)) + w * w * I(s), Q=Q, J=n * Q,
               Mz=2 * I(dz ** 2), Mx=I(dr ** 2) + wind, stress=wind, peak=float(np.abs(f).max()), residual=float(np.abs(res).max()), edge=float(np.abs(F[:, -1]).max()))
    return out, g, f


def modes(g, f, n, w, b, p, par, target, k=4):
    """Vibrations exp(i(p phi - s t)) riding on the state. Returns s^2 at rest and s when it turns, nearest to the target."""
    s = f * f
    V, W, m = V1(s, b) + s * V2(s, b) - w * w, s * V2(s, b), len(f)
    A = np.zeros((2 * m, 2 * m))
    i = np.arange(m)
    A[:m, :m], A[m:, m:] = -g.lap(n + p, par), -g.lap(n - p, par)
    A[i, i] += V
    A[m + i, m + i] += V
    A[i, m + i] += W
    A[m + i, i] += W
    if w == 0:
        lu = la.lu_factor(A - target * np.eye(2 * m))
        op = sla.LinearOperator((2 * m,) * 2, matvec=lambda v: la.lu_solve(lu, v))
        val, vec = sla.eigs(op, k=k)
        return target + 1 / val, vec
    # A x - S s x - s^2 x = 0 with S = +-2w on the two sidebands:  (A - S c - c^2 - (S + 2c) e - e^2) x = 0, s = c + e
    S = np.r_[np.full(m, 2 * w), np.full(m, -2 * w)]
    lu = la.lu_factor(A - np.diag(S * target + target ** 2))
    T = S + 2 * target

    def mv(v):                                     # inverse of the companion form in e
        x, y = v[:2 * m], v[2 * m:]
        u = la.lu_solve(lu, y + T * x)
        return np.r_[u, x]
    op = sla.LinearOperator((4 * m,) * 2, matvec=mv, dtype=complex)
    val, vec = sla.eigs(op, k=k)
    return target + 1 / val, vec[:2 * m]


def law(p, par):
    """Relativistic ring at rest: s^2 R^4 U/B."""
    return p * p * (p * p - 1) if par < 0 else p * p * (p * p - 1) ** 2 / (p * p + 1)


def static(n, half=6.5, h=.16):
    t = tube(-1.0, 0.0)
    U = 2 * t["N"]                                                    # energy per length at zero tension with q = 1
    B, lag = bending(t, 1.0, 0.0)
    o, g, f = ring(n, 0., 0., float(n), half, h)
    out = dict(kind="static", n=n, half=half, h=h, state=o, U=U, B_tube=B, solvability=lag, B_energy=(o["E"] - 2 * np.pi * U * n) * n / np.pi,
               inertia_axis=o["Mz"] / o["E"], inertia_plane=o["Mx"] / o["E"], modes=[])
    for p, par in ((1, -1), (1, 1), (2, 1), (2, -1), (3, 1), (3, -1)):
        pred = B * law(p, par) / U / n ** 4
        v = modes(g, f, n, 0., 0., p, par, pred * 1.01 if p > 1 else 1e-7, k=2)[0].real
        s2 = float(v[np.argmin(abs(v - pred))])
        out["modes"].append(dict(p=p, parity=par, predicted_s2=pred, field_s2=s2, ratio=s2 / pred if pred else None))
    return out


def turning(n, k2, b, half, h):
    from loop_worldsheet import in_plane
    t = tube(k2, b)
    q2 = t["G"] / 2 / t["N"]
    q, w = np.sqrt(q2), np.sqrt(k2 + q2)
    R, d = n / q, 2e-3
    k1 = (tube(k2 + d, b)["N"] - tube(k2 - d, b)["N"]) / (2 * d) / t["N"]
    o, g, f = ring(n, w, b, R, half, h)
    Om, M, J = w / n, o["E"], o["J"]
    s1 = 2 * Om * (1 - J * Om / M)                                    # out-of-plane law, no equation of state
    out = dict(kind="turning", n=n, k2=k2, b=b, half=half, h=h, state=o, R_thin=R, R_from_mass=float(np.sqrt(J / (Om * (M - J * Om)))), JOm_over_M=J * Om / M,
               sound2=1 / (1 + 2 * k2 * k1), modes=[])
    for p in (1, 2, 3):
        v = modes(g, f, n, w, b, p, -1, p * s1 * 1.003, k=2)[0]
        s = v[np.argmin(abs(v - p * s1))]
        out["modes"].append(dict(p=p, parity=-1, predicted=p * s1, field=float(s.real), ratio=float(s.real / (p * s1))))
    for p in (2, 3):
        r = in_plane(p, w, q, R, k1)
        for x in r[(abs(r) > 1e-9) & (r.imag > -1e-9)]:
            v = modes(g, f, n, w, b, p, 1, x * 1.01 + 1e-5, k=1)[0][0]
            out["modes"].append(dict(p=p, parity=1, predicted=[float(x.real), float(x.imag)], field=[float(v.real), float(v.imag)]))
    return out


if __name__ == "__main__":
    a = [float(x) for x in sys.argv[3:]]
    r = static(int(a[0])) if sys.argv[1] == "static" else turning(int(a[0]), *a[1:])
    with open(sys.argv[2], "w") as fh:
        fh.write(json.dumps(r, indent=1) + "\n")
