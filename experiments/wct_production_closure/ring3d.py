"""Python side of ring3d.c: initial data from the axially symmetric solution, disturbances, time evolution, diagnostics.

disturb(): the ring is moved bodily by a smooth map x -> x + u(x), fields pulled back (n(x) = n0(x - u), A_i = d_i psi_j A0_j), so gauge fields stay consistent.
kick(): random smooth velocities with n.v = 0 and no phi charge, so Gauss's law holds from the start.
measure(): energy, degree, Gauss's law, and the line |sigma|^2-weighted position in every angular bin, Fourier transformed in the angle.
"""
import ctypes as ct
import subprocess
import tempfile
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter

from coupled_ring import Coupled, line

HERE = Path(__file__).resolve().parent


class Par(ct.Structure):
    _fields_ = [("N0", ct.c_int), ("N1", ct.c_int), ("N2", ct.c_int), ("h", ct.c_double), ("s", ct.c_double), ("m2", ct.c_double)]


_L = []


def lib(fast=False):
    """ring3d.c, or the same time step eight sites at a time (ring3d_simd.c, function run only)."""
    if not _L:
        for name in ("ring3d", "ring3d_simd"):
            so = Path(tempfile.mkdtemp()) / f"{name}.so"
            subprocess.run(["gcc", "-O3", "-march=native", "-fopenmp", "-fno-math-errno", "-Wno-psabi", "-shared", "-fPIC", "-o", str(so), str(HERE / f"{name}.c"), "-lm"], check=True)
            _L.append(ct.CDLL(str(so)))
        _L[0].gauss.restype = ct.c_double
    return _L[fast]


ptr = lambda a: None if a is None else a.ctypes.data_as(ct.POINTER(ct.c_double))


class Box:
    def __init__(self, half, height, h, s, m2):
        n, m = 2 * int(round(half / h)), 2 * int(round(height / h))
        self.P = Par(n, n, m, h, s, m2)
        self.h, self.sh = h, (n, n, m)
        ax = lambda k: h * (np.arange(k) - (k - 1) / 2)
        self.x = np.meshgrid(ax(n), ax(n), ax(m), indexing="ij")
        self.f, self.p = np.zeros((*self.sh, 7)), np.zeros((*self.sh, 7))
        d = np.minimum.reduce([half - np.abs(self.x[0]), half - np.abs(self.x[1]), height - np.abs(self.x[2])])
        self.sponge = np.ascontiguousarray(1. * np.clip(1 - d / 2., 0, 1) ** 2)
        self.t = 0.

    def fill(self, g, shift=None, centre=(0, 0, 0), mirror=False):
        """Ring g (a solved Coupled object without photon) at a centre, moved by shift(x, y, z) -> (3, ...)."""
        nr, nz = g.sh
        F = g.F.reshape(-1, nr, nz)
        r, z = np.r_[-g.r[2::-1], g.r], np.r_[-g.z[::-1], g.z]

        def spline(i, evenr, evenz, rr=None, zz=None):
            v = np.concatenate([evenz * F[i][:, ::-1], F[i]], 1)
            v = np.concatenate([evenr * v[2::-1], v], 0)
            return v
        grid = dict(X=spline(0, 1, 1), Y=spline(1, 1, -1), Z=spline(2, 1, 1))
        fun = {k: RectBivariateSpline(r, z, v) for k, v in grid.items()}
        ra = np.r_[(g.r[1:] + g.r[:-1]) / 2]
        ar = F[4][:-1]
        ar = np.concatenate([-ar[:, ::-1], ar], 1)
        ra2 = np.r_[-ra[1::-1], 0., ra]
        ar = np.concatenate([-ar[1::-1], np.zeros((1, ar.shape[1])), ar], 0)
        fun["Ar"] = RectBivariateSpline(ra2, z, ar)
        za = np.r_[0., (g.z[1:] + g.z[:-1]) / 2]
        az = np.concatenate([F[6][:, :0:-1], F[6]], 1)
        az = np.concatenate([az[2::-1], az], 0)
        fun["Az"] = RectBivariateSpline(r, np.r_[-za[:0:-1], za], az)
        psi = lambda q: np.array(q) - np.array(centre).reshape(3, 1, 1, 1) - (0 if shift is None else shift(*q))
        at = lambda k, y: fun[k].ev(np.hypot(y[0], y[1]), y[2])
        y = psi(self.x)
        ph = np.arctan2(y[1], y[0])
        X, Y, Z = at("X", y), at("Y", y), at("Z", y)
        n = np.stack([X, Y, Z * np.cos(g.n * ph), Z * np.sin(g.n * ph)], -1)
        self.f[..., :4] = n / np.sqrt((n ** 2).sum(-1, keepdims=True))
        for i in range(3):
            q = [a + (self.h / 2 if j == i else 0) for j, a in enumerate(self.x)]
            y = psi(q)
            e = 1e-4
            dy = (psi([a + (e if j == i else 0) for j, a in enumerate(q)]) - psi([a - (e if j == i else 0) for j, a in enumerate(q)])) / (2 * e)
            rr = np.hypot(y[0], y[1]) + 1e-12
            Ar, Az = at("Ar", y), at("Az", y)
            self.f[..., 4 + i] = Ar * (y[0] * dy[0] + y[1] * dy[1]) / rr + Az * dy[2]
        self.p[...] = 0
        self.f = np.ascontiguousarray(self.f)

    def energies(self):
        e = np.zeros(3)
        lib().rhs(ct.byref(self.P), ptr(self.f), ptr(self.p), None, None, ptr(e), 1)
        return e

    def wall(self):
        """Magnetic energy of the plaquettes based on the outermost layer. It drives the links next to it but is missing from energies(); K + V + wall is what the motion conserves."""
        A, tot = self.f[..., 4:], 0.
        for d in range(3):
            e = (d + 1) % 3
            step = lambda a, ax: np.concatenate([np.take(a, range(1, a.shape[ax]), ax), np.take(a, [-1], ax)], ax)
            B = (step(A[..., e], d) - A[..., e] - step(A[..., d], e) + A[..., d]) / self.h
            edge = np.ones(self.sh, bool)
            edge[1:-1, 1:-1, 1:-1] = False
            for ax in (d, e):                                         # both forward neighbours must exist
                edge[tuple(-1 if j == ax else slice(None) for j in range(3))] = False
            tot += .5 * float((B[edge] ** 2).sum()) * self.h ** 3
        return tot

    def run(self, dt, steps, sponge=False, friction=0., fast=True):
        lib(fast).run(ct.byref(self.P), ptr(self.f), ptr(self.p), ct.c_double(dt), int(steps), ptr(self.sponge) if sponge else None, ct.c_double(friction))
        if friction == 0:
            self.t += dt * steps

    def gauss(self):
        return float(lib().gauss(ct.byref(self.P), ptr(self.f), ptr(self.p)))

    def relax(self, time=40., dt=.08):
        """Friction, with the momenta removed whenever the kinetic energy has passed a maximum."""
        E = [self.energies()[1]]
        for _ in range(int(time / (5 * dt))):
            self.run(dt, 5, friction=1.)
            E.append(float(self.energies()[:2].sum()))
        self.p[...] = 0
        return E

    def kick(self, energy, seed, width=1.5):
        rng = np.random.default_rng(seed)
        n = self.f[..., :4]
        v = np.stack([gaussian_filter(rng.normal(size=self.sh), width / self.h) for _ in range(4)], -1)
        env = gaussian_filter(n[..., 2] ** 2 + n[..., 3] ** 2, 1. / self.h)
        v *= env[..., None]

        def clean(v):
            v = v - (v * n).sum(-1, keepdims=True) * n
            q = np.stack([-n[..., 1], n[..., 0]], -1)
            return v, q
        v, q = clean(v)
        p = np.zeros_like(self.p)
        p[..., :4] = v
        p = np.ascontiguousarray(p)
        lib().rhs(ct.byref(self.P), ptr(self.f), ptr(p), None, None, None, 2)          # p = tangent part of 2 G v
        rho = (n[..., 0] ** 2 + n[..., 1] ** 2)
        c = (p[..., :2] * q).sum(-1) / np.maximum(rho, 1e-9)
        c[rho < 1e-6] = 0
        p[..., :2] -= c[..., None] * q                                 # no phi charge; q is tangent to the sphere
        self.p[...] = p
        K = self.energies()[0]
        self.p *= np.sqrt(energy / K)

    def turns(self, values=((.5, .2, .6, .58), (-.3, .45, -.5, .67))):
        """Ring number as an integer: signed count of the points of space that map to a regular value (affine map on six tetrahedra per cell, projected to the sphere)."""
        n, out = self.f[..., :4], []
        for y in values:
            y = np.array(y) / np.linalg.norm(y)
            d = n @ y
            near = np.zeros(tuple(k - 1 for k in self.sh), bool)
            corner = {c: tuple(slice(i, k - 1 + i) for i, k in zip(c, self.sh)) for c in np.ndindex(2, 2, 2)}
            for c in corner.values():
                near |= d[c] > .5
            at = np.nonzero(near)
            v = {c: n[at[0] + c[0], at[1] + c[1], at[2] + c[2]] for c in corner}
            total = 0
            for perm in permutations(range(3)):
                path = [(0, 0, 0)]
                for i in perm:
                    path.append(tuple(a + (j == i) for j, a in enumerate(path[-1])))
                N = np.stack([v[c] for c in path], -1)                 # columns: the four corners of the tetrahedron
                det = np.linalg.det(N)
                ok = np.abs(det) > 1e-14
                c = np.linalg.solve(N[ok], np.broadcast_to(y[:, None], (int(ok.sum()), 4, 1)))[..., 0]
                total += int((np.linalg.det(np.eye(3)[list(perm)]) * np.sign(det[ok]) * (c > 0).all(-1)).sum())
            out.append(total)
        return out

    def measure(self, bins=64, pmax=8):
        E = self.energies()
        w = (self.f[..., 2] ** 2 + self.f[..., 3] ** 2)
        w = np.where(w > .3, w, 0) ** 2
        x, y, z = self.x
        tot = w.sum()
        c = [float((w * a).sum() / tot) for a in self.x]
        ph, r = np.arctan2(y - c[1], x - c[0]), np.hypot(x - c[0], y - c[1])
        b = np.floor((ph / (2 * np.pi) + .5) * bins).astype(int) % bins
        cnt = np.bincount(b.ravel(), w.ravel(), bins)
        with np.errstate(all="ignore"):
            rad, hei = np.bincount(b.ravel(), (w * r).ravel(), bins) / cnt, np.bincount(b.ravel(), (w * (z - c[2])).ravel(), bins) / cnt
        gap = int((cnt < .05 * cnt.mean()).sum())
        fr = lambda v: (np.fft.rfft(np.nan_to_num(v))[:pmax + 1] / bins * 2)
        return dict(t=self.t, K=E[0], V=E[1], wall=self.wall(), degree=E[2], turns=self.turns(), gauss=self.gauss(), centre=c, radius=float(np.nanmean(rad)), gap=gap,
                    inp=[[float(v.real), float(v.imag)] for v in fr(rad)], out=[[float(v.real), float(v.imag)] for v in fr(hei)], peak=float((self.f[..., 2] ** 2 + self.f[..., 3] ** 2).max()))


def wave(R, p, amp, plane, core=3.5):
    """Displacement of a length-keeping vibration with p waves."""
    def u(x, y, z):
        r, ph = np.hypot(x, y) + 1e-12, np.arctan2(y, x)
        d = np.hypot(r - R, z)
        w = amp * np.exp(-(d / core) ** 4) * r ** 2 / (r ** 2 + (R / 4) ** 2)
        if not plane:
            return np.array([0 * w, 0 * w, w * np.cos(p * ph)])
        a, b = w * np.cos(p * ph), -w / p * np.sin(p * ph)
        return np.array([a * x / r - b * y / r, a * y / r + b * x / r, 0 * w])
    return u


def ring(n, h2=.2, s=1., m2=.1):
    return Coupled(line(s, m2), n, h2, 0., 6., 2.).solve()


if __name__ == "__main__":                                            # conservation check on a bare lattice ring with a kick; no stability statement
    import time
    g = ring(4)
    b = Box(8.5, 6., .3, 1., .1)
    b.fill(g)
    print("lattice", b.sh, "energy", b.energies(), "2D", g.E, "R", g.R)
    t0 = time.time()
    E = b.relax(8.)
    print("relaxed", E[0], E[-1], "sec", time.time() - t0)
    b.kick(3., 1)
    m0 = b.measure()
    for dt, k in ((.1, 20), (.05, 40)):
        f, p = b.f.copy(), b.p.copy()
        t0 = time.time()
        b.run(dt, k)
        m = b.measure()
        print("dt", dt, "energy change", m["K"] + m["V"] - m0["K"] - m0["V"], "K", m0["K"], m["K"], "degree", m0["degree"], m["degree"], "gauss", m0["gauss"], m["gauss"], "s/step", (time.time() - t0) / k)
        b.f, b.p, b.t = f, p, 0.
