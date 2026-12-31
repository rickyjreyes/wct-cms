"""Vibrations of a ring at rest with its electromagnetic field, from the linearised field equations of all ten fields.

Second, independent implementation (the first is healthy_modes.py of the observable study): staggered cells for both gauge fields, graded mesh that carries the
photon field far outside the ring, separate matter and field energies. Fields: (Re phi, Im phi, sigma e^{-i n angle}) on the unit sphere, A for phi, a for sigma.
  energy density |D n|^2 + s (areas)^2 + m2 |sigma|^2 + |curl A|^2/2 + |curl a|^2/(2 k),   k = e^2/g^2 with e the charge of the wave quantum; k = 0 drops a.
Gauge potentials sit on the links, so the lattice energy is exactly invariant under both gauge groups. Perturbation exp(i p angle), either reflection.
A true mode obeys both Gauss laws; their squares are added to the static form, which lifts gauge directions and leaves true modes where they are.
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import sympy as sy
from scipy.sparse.linalg import eigsh, splu

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wct_observable_completion"))
from tied_string import rest  # noqa: E402

NF = 10                                                               # n0..n3, Ar Aphi Az, ar aphi az
FLIP = np.array([1, -1, 1, 1, -1, -1, 1, 1, 1, -1])                   # reflection of each field in the even sector: A is axial-like (phi -> phi* under z -> -z)


def _local():
    v = sy.symbols("u0:22")   # n | n next r | n next z | Ar Az Aphi | ar az aphi | d_phi n
    r, hr, hz, a, b, N, s, m2 = par = sy.symbols("r hr hz a b N s m2")
    n, nr, nz, dn = v[:4], v[4:8], v[8:12], v[18:22]

    def link(x, A, c, sign, h):
        p, q, u, w = sy.cos(sign * h * A), sy.sin(sign * h * A), sy.cos(sign * h * c), sy.sin(sign * h * c)
        y = (p * x[0] + q * x[1], p * x[1] - q * x[0], u * x[2] + w * x[3], u * x[3] - w * x[2])
        return [sign * (i - j) / h for i, j in zip(y, n)]
    turn = N / r - v[17]
    D = [link(nr, v[12], v[15], a, hr), [dn[0] / r + v[14] * n[1], dn[1] / r - v[14] * n[0], dn[2] / r - turn * n[3], dn[3] / r + turn * n[2]], link(nz, v[13], v[16], b, hz)]
    dot = lambda x, y: sum(i * j for i, j in zip(x, y))
    e = sum(dot(x, x) for x in D) + m2 * (n[2] ** 2 + n[3] ** 2)
    e += s * sum(dot(D[i], D[i]) * dot(D[j], D[j]) - dot(D[i], D[j]) ** 2 for i, j in ((0, 1), (0, 2), (1, 2)))
    G = [[(1 + s * sum(dot(x, x) for x in D) if i == j else 0) - s * sum(x[i] * x[j] for x in D) for j in range(4)] for i in range(4)]
    P = (*v, *par)
    g = [sy.diff(e, x) for x in v]
    H = [(i, j, sy.diff(g[i], v[j])) for i in range(22) for j in range(i, 22)]
    H = [q for q in H if q[2] != 0]
    lam = lambda x: sy.lambdify(P, x, "numpy", cse=True)
    return lam([e, *g]), [(i, j) for i, j, _ in H], lam([q[2] for q in H]), lam([G[i][j] for i in range(4) for j in range(4)])


_F = []
FIELD = [0, 1, 2, 3] * 3 + [4, 6, 5, 7, 9, 8, 0, 1, 2, 3]


def graded(inner, h, far, grow=1.12):
    x, d = [h / 2], h
    while x[-1] < far:
        if x[-1] > inner:
            d *= grow
        x.append(x[-1] + d)
    return np.array(x)


class Coupled:
    def __init__(self, t, n, h, k, pad=5., far=6.):
        if not _F:
            _F.extend(_local())
        self.n, self.h, self.k, self.p, self.R0 = n, h, k, (t.s, t.m2), n / t.q
        self.photon = k > 0
        self.r, self.z = graded(self.R0 + pad, h, far * self.R0 + pad), graded(pad, h, far * self.R0 + pad)
        self.sh = nr, nz = len(self.r), len(self.z)
        self.N = nr * nz
        self.hr, self.hz = np.diff(self.r), np.diff(self.z)
        edge = lambda x, d: np.r_[x[0], (x[1:] + x[:-1]) / 2, x[-1]]
        er, ez = edge(self.r, self.hr), edge(self.z, self.hz)
        er[0], ez[0] = 0, 0
        self.cr, self.cz = np.diff(er), np.diff(ez)                    # cell widths of the nodes
        rr, zz = np.meshgrid(self.r - self.R0, self.z, indexing="ij")
        d = np.hypot(rr, zz)
        f = np.interp(d, t.x, t.f)
        F = np.zeros((NF, nr, nz))
        F[0], F[1], F[2] = np.sin(f) * rr / d, np.sin(f) * zz / d, np.cos(f)
        pot = lambda x, y: (1 - np.interp(np.hypot(x, y), t.x, t.a)) / np.hypot(x, y) ** 2
        F[4, :-1] = -(pot(rr[:-1] + self.hr[:, None] / 2, zz[:-1]) * zz[:-1])
        F[6] = pot(rr, zz - np.r_[2 * self.z[0], self.hz] / 2) * rr   # Az[j] between j - 1 and j; Az[0] crosses the mirror
        self.F = F.reshape(NF, -1)
        self.fieldform = {}

    # --- operators -------------------------------------------------------------------------------------------------------------------------------------
    def shift(self, a, b, par):
        """Operators that carry the ten fields to the 22 local arguments of the corner with links (a in r, b in z)."""
        nr, nz = self.sh
        up = lambda m: sp.diags([np.ones(m - 1)], [1], format="csr")
        Ir, Iz = sp.identity(nr, format="csr"), sp.identity(nz, format="csr")
        K = lambda x, y: sp.kron(x, y, format="csr")
        Rn = up(nr) if a > 0 else up(nr).T
        Rl = Ir if a > 0 else up(nr).T

        def Zn(q):
            m = sp.lil_matrix(up(nz) if b > 0 else up(nz).T)
            if b < 0:
                m[0, 0] = q
            return sp.csr_matrix(m)

        Zl = up(nz) if b > 0 else Iz
        one = K(Ir, Iz)
        return [one] * 4 + [K(Rn, Iz)] * 4 + [K(Ir, Zn(q)) for q in par[:4]] + [K(Rl, Iz), K(Ir, Zl), one, K(Rl, Iz), K(Ir, Zl), one] + [one] * 4

    def corners(self):
        nr, nz = self.sh
        for a in (1, -1):
            for b in (1, -1):
                hr = np.r_[self.hr, self.hr[-1]] if a > 0 else np.r_[self.hr[0], self.hr]
                hz = np.r_[self.hz, self.hz[-1]] if b > 0 else np.r_[2 * self.z[0], self.hz]
                w = (2 * np.pi * self.r * hr / 2)[:, None] * (hz / 2 * 2)[None, :]        # both halves in z
                w[-1 if a > 0 else 0] = 0
                if b > 0:
                    w[:, -1] = 0
                ones = np.ones((nr, nz))
                yield a, b, w.ravel(), ((self.r[:, None] * ones).ravel(), (hr[:, None] * ones).ravel(), (hz[None, :] * ones).ravel(), a, b, self.n, *self.p)

    def curl(self, p, par):
        """Lattice curl of (Ar, Aphi, Az) on faces, face weights, the gradient that generates gauge directions, link weights. par: reflection of the gauge
        function, equal to that of Ar and Aphi. Az[j] sits between z[j-1] and z[j]; Az[0] crosses the mirror."""
        nr, nz = self.sh
        r, hr, z0 = self.r, self.hr, self.z[0]
        hz = np.r_[2 * z0, self.hz]
        lz = np.r_[z0, self.hz]                                       # share of one half space
        Dr = sp.diags([-1 / hr, 1 / hr], [0, 1], shape=(nr - 1, nr), format="csr")
        Dz = sp.diags([1 / hz, -1 / hz[1:]], [0, -1], format="lil")
        Dz[0, 0] = (1 - par) / hz[0]
        Dz = sp.csr_matrix(Dz)
        Ir, Iz = sp.identity(nr, format="csr"), sp.identity(nz, format="csr")
        K = lambda x, y: sp.kron(x, y, format="csr")
        Z = lambda a: sp.csr_matrix((a, self.N))
        rm = (r[1:] + r[:-1]) / 2
        Er = Ir[:-1]
        C = sp.bmat([[K(Er, Dz), Z((nr - 1) * nz), -K(Dr, Iz)],
                     [Z(self.N), -K(Ir, Dz), K(sp.diags(1j * p / r), Iz)],
                     [-K(sp.diags(1j * p / rm) @ Er, Iz), K(sp.diags(1 / rm) @ Dr @ sp.diags(r), Iz), Z((nr - 1) * nz)]], format="csr")
        t = 4 * np.pi
        w = np.r_[np.outer(t * rm * hr, lz).ravel(), np.outer(t * r * self.cr, lz).ravel(), np.outer(t * rm * hr, self.cz).ravel()]
        G = sp.vstack([K(sp.vstack([Dr, sp.csr_matrix((1, nr))]), Iz), K(sp.diags(1j * p / r), Iz), K(Ir, Dz)], format="csr")
        v = np.r_[np.outer(t * np.r_[rm * hr, 0], self.cz).ravel(), np.outer(t * r * self.cr, self.cz).ravel(), np.outer(t * r * self.cr, lz).ravel()]
        return C, w, G, v

    # --- energy ----------------------------------------------------------------------------------------------------------------------------------------
    def fields(self, p, par):
        """Curl-curl forms of both gauge fields. The hidden field: gauge function has reflection -par; the photon's gauge function +par."""
        key = (p, par)
        if key not in self.fieldform:
            out = []
            for odd, e2 in ((-par, 1.), (par, self.k)):
                C, w, G, v = self.curl(p, odd)
                q = 1 / (2 * e2) if e2 > 0 else 0.
                out.append(((C.conj().T @ sp.diags(w * q) @ C).tocsr(), G, v * q))
            self.fieldform[key] = out
        return self.fieldform[key]

    def energy(self, F=None):
        F = self.F if F is None else F
        E, g = 0., np.zeros((NF, self.N))
        for a, b, w, pr in self.corners():
            op = self.shift(a, b, FLIP)
            arg = [0 * F[0] if i > 17 else o @ F[f] for i, (o, f) in enumerate(zip(op, FIELD))]
            e = [np.broadcast_to(np.asarray(x, float), self.N) for x in _F[0](*arg, *pr)]
            E += float(w @ e[0])
            for i in range(18):
                g[FIELD[i]] += op[i].T @ (w * e[1 + i])
        for (Q, _, _), at in zip(self.fields(0, 1), (4, 7)):
            x = F[at:at + 3].ravel()
            y = (Q @ x).real
            E += float(x @ y)
            g[at:at + 3] += 2 * y.reshape(3, -1)
        return E, g

    def tangent(self):
        x, y, s = self.F[:3]
        o = np.zeros(self.N)
        d = np.array([-y, x]) / np.hypot(x, y)
        T = np.array([[d[0], d[1], o, o], [d[1] * s, -d[0] * s, d[0] * y - d[1] * x, o], [o, o, o, o + 1]])
        one = sp.identity(self.N)
        m = 6 if self.photon else 3
        return sp.bmat([[sp.diags(T[c][i]) for c in range(3)] + [None] * m if i < 4 else [None] * 3 + [one if i - 4 == j else None for j in range(m)] for i in range(4 + m)], format="csr")

    def forms(self, p, par, c=1.):
        N, F, sign = self.N, self.F, FLIP * par
        nf = 10 if self.photon else 7
        blank = lambda: sp.csr_matrix((N, N), dtype=complex)
        K, M = [[blank() for _ in range(nf)] for _ in range(nf)], [[blank() for _ in range(nf)] for _ in range(nf)]
        grad = self.energy()[1]
        for a, b, w, pr in self.corners():
            op = self.shift(a, b, FLIP)
            arg = [0 * F[0] if i > 17 else o @ F[f] for i, (o, f) in enumerate(zip(op, FIELD))]
            op = self.shift(a, b, sign)
            op = [1j * p * o if i > 17 else o for i, o in enumerate(op)]
            for (i, j), x in zip(_F[1], _F[2](*arg, *pr)):
                fi, fj = FIELD[i], FIELD[j]
                if fi >= nf or fj >= nf:
                    continue
                t = op[i].conj().T @ sp.diags(w * np.broadcast_to(np.asarray(x, float), N) / 2) @ op[j]
                K[fi][fj] = K[fi][fj] + t
                if i != j:
                    K[fj][fi] = K[fj][fi] + t.conj().T
            for q, x in enumerate(_F[3](*arg, *pr)):
                M[q // 4][q % 4] = M[q // 4][q % 4] + sp.diags(w * np.broadcast_to(np.asarray(x, float), N))
        mu = (grad[:4] * F[:4]).sum(0) / 2
        for i in range(4):
            K[i][i] = K[i][i] - sp.diags(mu)
        K, M = sp.bmat(K, format="csr"), sp.bmat(M, format="csr")
        X = []
        ff = self.fields(p, par)
        pad = lambda Q, at, size: sp.block_diag([sp.csr_matrix((at * N, at * N)), Q, sp.csr_matrix(((nf - at) * N - size, (nf - at) * N - size))], format="csr")
        for i, at in enumerate((4, 7) if self.photon else (4,)):
            Q, G, v = ff[i]
            K, M = K + pad(Q, at, 3 * N), M + pad(sp.diags(v), at, 3 * N)
            zero = sp.csr_matrix((N, N))
            rot = [sp.diags(-F[1]), sp.diags(F[0]), zero, zero] if at == 4 else [zero, zero, sp.diags(-F[3]), sp.diags(F[2])]
            low = [sp.csr_matrix((3 * N, N)), G] if at == 7 else [G] + ([sp.csr_matrix((3 * N, N))] if self.photon else [])
            X.append(sp.vstack([*rot, *low], format="csr"))
        X = sp.hstack(X, format="csr")
        nr, nz = self.sh
        used = np.ones((nf - 1, nr, nz), bool)
        for at in (3, 6)[:1 + self.photon]:
            used[at, -1] = False
            used[at + 2, :, 0] = FLIP[at + 3] * par > 0               # Az on the mirror vanishes when it is odd
        P = sp.csc_matrix(self.tangent())[:, used.ravel()]
        C = X.conj().T @ M @ P
        vol = np.tile(np.outer(4 * np.pi * self.r * self.cr, self.cz).ravel(), 1 + self.photon)
        scale = np.concatenate([np.full(N, 1.), np.full(N, self.k)])[:len(vol)]      # Gauss density of the photon is 1/k times larger
        self.gauge_leak = float(abs(P.T @ K @ X).max())
        return P.T @ K @ P + c * C.conj().T @ sp.diags(scale / vol) @ C, P.T @ M @ P, C, P, grad

    def solve(self, tol=2e-9, steps=60):
        shift, (E, g) = .1, self.energy()
        for it in range(steps):
            K, M, _, P, g = self.forms(0, 1)
            gt = P.T @ g[:P.shape[0] // self.N].ravel()
            self.force = float(np.abs(gt).max())
            if self.force < tol:
                break
            while True:
                v = splu(sp.csc_matrix((K + (shift + 1e-9) * M).real)).solve(-gt / 2)
                v *= min(1, .3 / np.abs(v).max())
                F = self.F.copy()
                F[:P.shape[0] // self.N] += (P @ v).reshape(-1, self.N)
                F[:4] /= np.sqrt((F[:4] ** 2).sum(0))
                En = self.energy(F)[0]
                if En <= E + 1e-9 * abs(E):
                    break
                shift = max(4 * shift, 1e-3)
                if shift > 1e6:
                    raise RuntimeError("no descent")
            self.F, E, shift = F, En, shift / 8
        self.E, self.steps = E, it
        w = self.F[2].reshape(self.sh) ** 2 * (self.r * self.cr)[:, None] * self.cz
        self.R = float((w * self.r[:, None]).sum() / w.sum())
        return self

    def current(self):
        """Number current round the ring, I = dE/d(n) taken from the azimuthal current density at the solution."""
        g = 0.
        for a, b, w, pr in self.corners():
            op = self.shift(a, b, FLIP)
            arg = [0 * self.F[0] if i > 17 else o @ self.F[f] for i, (o, f) in enumerate(zip(op, FIELD))]
            e = np.broadcast_to(np.asarray(_F[0](*arg, *pr)[1 + 17], float), self.N)
            g += float((-w * e / (2 * np.pi * pr[0])).sum())
        return g

    def modes(self, p, par, k=3, near=-1e-3):
        K, M, C, *_ = self.forms(p, par)
        val, vec = eigsh(sp.csc_matrix(K), k=k, M=sp.csc_matrix(M), sigma=near)
        i = np.argsort(val)
        vol = np.tile(np.outer(4 * np.pi * self.r * self.cr, self.cz).ravel(), 1 + self.photon)
        return dict(p=p, par=par, omega2=val[i].tolist(), gauss=[float((np.abs(C @ vec[:, a]) ** 2 / vol).sum()) for a in i], gauge_leak=self.gauge_leak, hermitian=float(abs(K - K.conj().T).max()))


def line(s, m2, n=300):
    from coupling_region import line as scan
    q = scan(s, m2, 160)["q"]
    t, _ = rest(q - .02, q + .02, s=s, m2=m2, n=n)
    return t


def charge(t, B, n, x):
    """Ratio k = e^2/g^2 that gives the self-field strength x at winding n."""
    return 4 * np.pi * B * t.q ** 4 * x / (t.E ** 2 * n * n)


def main(out, n, h, x, s=1., m2=.1, sectors="2-,2+,3-,3+", pad=5., far=6.):
    n = int(n)
    t = line(s, m2)
    B = t.bending()["B"]
    k = charge(t, B, n, x)
    g = Coupled(t, n, h, k, pad, far).solve()
    rows = []
    for w in sectors.split(","):
        p = int(w[:-1])
        par = (1 if w[-1] == "+" else -1) * (-1) ** p                 # physical parity -> reflection
        thin = None if p < 2 else p * p * (p * p - 1) * (1 if par < 0 else (p * p - 1) / (p * p + 1)) * B / (t.E * g.R0 ** 4)
        r = g.modes(p, par, near=-1e-3 if thin is None else -.02 * thin)
        r.update(level=w, thin=thin)
        rows.append(r)
    r = dict(n=n, h=h, x=x, k=k, s=s, m2=m2, pad=pad, far=far, B=B, U=t.E, q=t.q, E=g.E, R=g.R, R_thin=g.R0, current=g.current(), current_thin=t.E / t.q, force=g.force, newton=g.steps, nodes=g.sh, rows=rows)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), *(float(v) for v in sys.argv[5:7]), *sys.argv[7:8], *(float(v) for v in sys.argv[8:]))
    print({k: v for k, v in r.items() if k != "rows"})
    for w in r["rows"]:
        print(w["level"], ["%.5e" % v for v in w["omega2"]], "thin", w["thin"], "gauss %.1e leak %.1e herm %.0e" % (w["gauss"][0], w["gauge_leak"], w["hermitian"]))
