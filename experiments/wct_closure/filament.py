"""Confined tubes and wound rings of the closure functional, and their small oscillations.

F[psi] = int a4|Lap psi|^2 - a2|grad psi|^2 + (beta/2)|psi|^4 + kr|Lap psi|^2/(|psi|^2+dr^2).
Units: length 1/ks with ks^2 = a2/(2 a4), amplitude dr, energy density a4 dr^2 ks^4. Two numbers are left,
A = kr/(a4 dr^2) and b = 4 beta dr^2 a4/a2^2, and the density is (1 + A/(1+|u|^2))|Lap u|^2 - 2|grad u|^2 + (b/2)|u|^4.

A cross-section (x, z) is discretised by sinc collocation, so there is no lattice pinning at order h^2. A ring is
psi = U(r,z) exp(i n phi) with r = R0 + x; a straight tube is psi = U(x,z) exp(i q s). The unknown is v = sqrt(r) U, for
which the Laplacian of the component exp(i m phi) is d2/dx2 + d2/dz2 + (1/4 - m^2)/r^2, a symmetric matrix.
Reflection z -> -z splits every mode into in-plane (even) and out-of-plane (odd) motion.
"""
import numpy as np
import scipy.linalg as la


def sinc2(N, h):
    """Second derivative on an infinite sinc grid."""
    i = np.arange(N)
    d = i[:, None] - i[None]
    with np.errstate(divide="ignore", invalid="ignore"):
        D = -2. * (-1.) ** d / (d * d) / h ** 2
    D[i, i] = -np.pi ** 2 / 3 / h ** 2
    return D


def bulk(A, b):
    r = max(0., np.sqrt(2 * A / b) - 1 - A)
    return dict(rho=r, k2=(1 + r) / (1 + r + A), e=-(1 + r) / (1 + r + A) + b * r / 2, spread=-1 / (1 + A), binds=b < 2 * A / (1 + A) ** 2)


class Section:
    """One turn number n (ring), or n=None with wavenumber q (straight tube, energies per unit length)."""

    def __init__(s, A, b, n=None, q=None, R0=None, half=21., h=.8):
        s.A, s.b, s.n, s.q, s.h = A, b, n, q, h
        Nx, Nz = 2 * int(round(half / h)), int(round(half / h))
        s.x = (np.arange(Nx) - (Nx - 1) / 2) * h
        s.z = (np.arange(Nz) + .5) * h
        X, Z = np.meshgrid(s.x, s.z, indexing="ij")
        s.keep = np.flatnonzero(np.hypot(X, Z).ravel() < half)         # a disc; the field is zero outside it
        s.X, s.Z = X.ravel()[s.keep], Z.ravel()[s.keep]
        s.r = s.X + R0 if n else np.ones(len(s.keep))
        s.R0 = R0
        if n:
            assert s.r.min() > 0
        s.dv = 2 * h * h * (2 * np.pi if n else 1.)                   # both halves in z
        Dx, D = sinc2(Nx, h), sinc2(2 * Nz, h)
        a, c = D[Nz:, Nz:], D[Nz:, :Nz][:, ::-1]
        s.flat = [(np.kron(Dx, np.eye(Nz)) + np.kron(np.eye(Nx), a + sg * c))[np.ix_(s.keep, s.keep)] for sg in (1, -1)]    # even, odd in z

    def lap(s, m=0., odd=0):
        """Laplacian on the component whose phase rate is n+m (ring, m integer) or q+m (tube, m a wavenumber)."""
        w = (.25 - (s.n + m) ** 2) / s.r ** 2 if s.n else -np.full(len(s.r), (s.q + m) ** 2)
        L = s.flat[odd].copy()
        L[np.diag_indices_from(L)] += w
        return L

    def dot(s, a, b): return float(a @ b) * s.dv

    def slope(s, v, L):
        rho, l = v * v / s.r, L @ v
        w = 1 / (1 + rho)
        E = float(((1 + s.A * w) * l * l + 2 * v * l + s.b / 2 * rho * v * v).sum()) * s.dv
        return E, L @ ((1 + s.A * w) * l) + 2 * l - s.A * w * w * l * l / s.r * v + s.b * rho * v

    def _parts(s, v, nu):
        L = s.lap()
        U, V = v / np.sqrt(s.r), (L @ v) / np.sqrt(s.r)
        w = 1 / (1 + U * U)
        c, e = -s.A * w * w * U * V, 2 * s.A * w ** 3 * U * U * V * V + s.b * U * U
        d = -nu - s.A * w * w * V * V + s.b * U * U
        def H(L):
            M = (L * (1 + s.A * w)) @ L + 2 * L
            M[np.diag_indices_from(M)] += d
            return M
        return c, e, H

    def real(s, v, nu):
        """Second variation of F - nu M for real, axisymmetric, z-even changes of U."""
        c, e, H = s._parts(v, nu)
        L = s.lap()
        M = H(L) + 2 * (c[:, None] * L + L * c)
        M[np.diag_indices_from(M)] += 2 * e
        return M

    def second(s, v, nu, m, odd):
        """Second variation on the pair of components n+m and n-m, with the given parity in z."""
        c, e, H = s._parts(v, nu)
        P, Q = s.lap(m, odd), s.lap(-m, odd)
        dg = lambda M: M + np.diag(e)
        pq = dg(c[:, None] * Q + P * c)
        return np.block([[dg(H(P) + c[:, None] * P + P * c), pq], [pq.T, dg(H(Q) + c[:, None] * Q + Q * c)]])

    def solve(s, nu, v=None, M=None, tol=1e-11):
        """Stationary state. Give nu, and the norm follows; or give the norm M, and nu follows."""
        L = s.lap()
        if v is None:
            v = np.sqrt(s.r) * np.exp(-(s.X ** 2 + s.Z ** 2) / 8)
        if M:
            v = v * np.sqrt(M / s.dot(v, v))
        for i in range(60):
            E, G = s.slope(v, L)
            if M:
                nu = float(v @ G / (v @ v))
            R = G - nu * v
            res = np.sqrt(R @ R / (v @ v))
            if res < tol:
                break
            J = s.real(v, nu)
            if M:
                K = np.block([[J, -v[:, None]], [-v[None], np.zeros((1, 1))]])
                d = la.solve(K, np.r_[-R, (v @ v - M / s.dv) / 2], assume_a="sym")[:-1]
            else:
                d = la.solve(J, -R, assume_a="sym")
            v = v + d * min(1., .5 * np.sqrt((v @ v) / (d @ d)))
        return v, dict(E=E, M=s.dot(v, v), nu=float(nu), res=float(res), steps=i)

    def relax(s, M, v=None, steps=400, tol=1e-3):
        """Descent at fixed norm, so that Newton starts near a minimum and not at some other critical point."""
        L = s.lap()
        Q = L + np.eye(len(L)) / (1 + s.A)
        T = la.cho_factor((1 + s.A / 2) * Q @ Q + .3 * np.eye(len(L)))
        v = np.sqrt(s.r) * np.exp(-(s.X ** 2 + s.Z ** 2) / 8) if v is None else v
        v = v * np.sqrt(M / s.dot(v, v))
        E, G = s.slope(v, L)
        for i in range(steps):
            nu = v @ G / (v @ v)
            R = G - nu * v
            if np.sqrt(R @ R / (v @ v)) < tol:
                break
            d, t = -la.cho_solve(T, R), 1.
            while t > 1e-8:
                y = v + t * d
                y *= np.sqrt(M / s.dot(y, y))
                Ey, Gy = s.slope(y, L)
                if Ey < E:
                    break
                t /= 2
            v, E, G = y, Ey, Gy
        return v

    def mean(s, v, f): return float((v * v * f).sum() / (v @ v))


def ring(A, b, n, turn, lam, nu=None, **k):
    """The ring with n turns of phase and norm `turn` per turn; or, given nu, the ring that has this multiplier."""
    s = Section(A, b, n=n, R0=n * lam / (2 * np.pi) + 6. / n, **k)
    v = s.relax(n * turn)
    v, o = s.solve(None, v, M=n * turn)
    if nu is not None:
        for t in np.linspace(0, 1, 5)[1:]:
            v, o2 = s.solve(o["nu"] + t * (nu - o["nu"]), v)
        o = o2
    o.update(n=n, R=s.mean(v, s.r), curvature=s.mean(v, 1 / s.r), edge=float(np.abs(v[np.hypot(s.X, s.Z) > .96 * s.x.max()]).max() / np.abs(v).max()))
    return s, v, o


def frequencies(H, G, tau=1., k=6, positive_only=False):
    """omega from tau w^2 x + G w sigma3 x = H x. Solved as a linear problem by shift and invert near zero."""
    import scipy.sparse.linalg as sl
    N = len(H) // 2
    sg = np.r_[np.ones(N), -np.ones(N)]
    sh = 1e-4j
    lu = la.lu_factor(H - sh * G * np.diag(sg) - sh * sh * tau * np.eye(2 * N))
    def solve(y):                                                      # (C - sh)^-1 for the companion form (x, w x)
        a, c = y[:2 * N], y[2 * N:]
        x = la.lu_solve(lu, c * tau + tau * sh * a + G * sg * a)
        return np.r_[x, a + sh * x]
    op = sl.LinearOperator((4 * N, 4 * N), matvec=solve, dtype=complex)
    m, X = sl.eigs(op, k=k, which="LM", tol=1e-10)
    w = sh + 1 / m
    i = np.argsort(abs(w))
    return w[i], X[:2 * N, i]


def tube(A, b, nu, q0, mu0, half=21., h=.8, dq=1e-3):
    """Straight tube with multiplier nu, at the wavenumber where its net tension vanishes, and the four numbers that fix the
    low modes of a ring: S = int (dU/dx)^2 (sideways inertia), mu, q, and K = q^2 d2/dq2 (E - nu mu) (stretching stiffness)."""
    from scipy.optimize import brentq
    last = {}
    def at(q):
        s = Section(A, b, q=q, half=half, h=h)
        v, o = s.solve(nu, last.get("v", None) if "v" in last else s.relax(mu0))
        last["v"] = v
        w, l = 1 / (1 + v * v), s.lap() @ v
        return s, v, o, o["E"] - nu * o["M"], -4 * q * float(((1 + A * w) * l * v + v * v).sum()) * s.dv
    def tension(q):
        t = at(q)
        return t[3] - q * t[4]
    q = brentq(tension, q0 - .004, q0 + .004, xtol=1e-9)
    s, v, o, g, J = at(q)
    S = -float(v @ (s.flat[0] @ v)) * s.dv / 2
    K = q * q * (at(q + dq)[4] - at(q - dq)[4]) / 2 / dq
    return dict(A=A, b=b, nu=nu, q=q, mu=o["M"], turn=2 * np.pi * o["M"] / q, S=S, K=K)
