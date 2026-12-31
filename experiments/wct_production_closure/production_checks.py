"""Second, independent derivation of the production side: nothing is taken from vertices.py except the numbers it is compared with.

spinors()     f fbar -> photon, Z -> scalar pair from explicit Dirac spinors, every helicity, integrated numerically
photons()     Compton amplitude with explicit polarisation vectors: gauge invariance; photon fusion summed over helicities
goldstones()  four-point amplitude read off the Lagrangian by inserting four plane waves; its partial waves; the energy where one reaches 1/2
massive()     the same for sigma+ sigma- -> sigma+ sigma- with the mass kept (no V exchange exists at tree level): how good is the massless cutoff?
table()       hadronic rate against the LHC SUSY cross-section group's right-handed slepton numbers (NLO+NLL, 13 TeV)
window()      share of the rate at pair masses below r m: what a cutoff E_U = r m leaves under control
"""
import itertools
import json
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

import rates
import vertices

G = np.diag([1., -1, -1, -1])
S0 = np.eye(2)
PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
GAMMA = [np.kron(PAULI[0], S0)] + [np.kron(1j * PAULI[1], p) for p in PAULI]
G5 = 1j * GAMMA[0] @ GAMMA[1] @ GAMMA[2] @ GAMMA[3]
slash = lambda p: sum(G[i, i] * p[i] * GAMMA[i] for i in range(4))
dot = lambda a, b: (a * np.diag(G) * b).sum()


def spinors(rs, m, Qf, T3, q, colour=1):
    """Cross section in pb from u, v spinors of massless fermions along z."""
    e2, sw2, mz, gz = 4 * np.pi * rates.alpha(rs), rates.SW2, rates.MZ, rates.GZ
    E, s = rs / 2, rs ** 2
    p1, p2 = np.array([E, 0, 0, E]), np.array([E, 0, 0, -E])
    b = np.sqrt(1 - 4 * m * m / s)
    # massless spinors as eigenvectors: columns of p-slash gamma0 span the solutions; fix norm u^dagger u = 2E and helicity by projection
    def sol(p, ch):
        P = (np.eye(4) + ch * G5) / 2 @ slash(p) @ GAMMA[0]
        w = P[:, np.argmax(np.abs(P).sum(0))]
        return w / np.linalg.norm(w) * np.sqrt(2 * E)
    x, w = leggauss(24)
    tot = 0.
    for c, wc in zip(x, w):
        k1, k2 = E * np.array([1, b * np.sqrt(1 - c * c), 0, b * c]), E * np.array([1, -b * np.sqrt(1 - c * c), 0, -b * c])
        K = slash(k1 - k2)
        for ch in (1, -1):                                            # +1 right, -1 left; antifermion spinor has the same chirality in the current
            t3 = T3 if ch < 0 else 0.
            pole = 1 / s * Qf * q + (t3 - Qf * sw2) * (-q * sw2) / (sw2 * (1 - sw2)) / (s - mz ** 2 + 1j * mz * gz)
            u, v = sol(p1, ch), sol(p2, ch)
            M = e2 * pole * (v.conj() @ GAMMA[0] @ K @ u)
            tot += wc * abs(M) ** 2 / 4
    return rates.GEV2_PB * tot * b / (32 * np.pi * s) / colour


def photons(rng):
    """Largest |M(eps -> k)| relative to |M| at random kinematics, and photon fusion against the closed form."""
    leak = 0.
    for _ in range(50):
        m = rng.uniform(.2, 2)
        p = np.r_[0, rng.normal(size=3)]
        p[0] = np.sqrt(m * m + (p[1:] ** 2).sum())
        k = np.r_[0, rng.normal(size=3)]
        k[0] = np.linalg.norm(k[1:])
        P = p + k
        d = rng.normal(size=3)
        d /= np.linalg.norm(d)
        w = dot(P, P) - m * m
        kk = w / (2 * (P[0] - P[1:] @ d)) * np.r_[1, d]
        pp = P - kk
        e1, e2 = rng.normal(size=4) + 1j * rng.normal(size=4), rng.normal(size=4) + 1j * rng.normal(size=4)
        e2 = e2 - e2[0] / kk[0] * kk

        def M(a, b):
            return 2 * dot(a, b) - dot(2 * p + k, a) * dot(2 * pp + kk, b) / (dot(p + k, p + k) - m * m) - dot(2 * pp - k, a) * dot(2 * p - kk, b) / (dot(p - kk, p - kk) - m * m)
        e1p, e2p = e1 - dot(e1, k) / (k[0] ** 2 + (k[1:] ** 2).sum()) * np.r_[k[0], -k[1:]], e2 - dot(e2, kk) / (kk[0] ** 2 + (kk[1:] ** 2).sum()) * np.r_[kk[0], -kk[1:]]
        leak = max(leak, abs(M(k, e2p)) / abs(M(e1p, e2p)), abs(M(e1p, kk)) / abs(M(e1p, e2p)))
    fusion = []
    for rs, m in ((3., 1.), (2.2, 1.), (10., 1.)):
        s, E = rs ** 2, rs / 2
        b = np.sqrt(1 - 4 * m * m / s)
        k1, k2 = np.array([E, 0, 0, E]), np.array([E, 0, 0, -E])
        pol = [np.array([0, 1, 0, 0]), np.array([0, 0, 1, 0])]
        x, w = leggauss(200)
        tot = 0.
        for c, wc in zip(x, w):
            for ph in (0., np.pi / 2):                                # the phi average needs two points for these polarisations
                n = np.array([np.sqrt(1 - c * c) * np.cos(ph), np.sqrt(1 - c * c) * np.sin(ph), c])
                p1, p2 = E * np.r_[1, b * n], E * np.r_[1, -b * n]
                for a, bb in itertools.product(pol, pol):
                    M = 2 * dot(a, bb) + 4 * dot(p1, a) * dot(p2, bb) / (dot(p1 - k1, p1 - k1) - m * m) + 4 * dot(p2, a) * dot(p1, bb) / (dot(p2 - k1, p2 - k1) - m * m)
                    tot += wc / 2 * (4 * np.pi / 137.036) ** 2 * M ** 2 / 4
        fusion.append(dict(rs=rs, m=m, helicity_sum=rates.GEV2_PB * tot * b / (32 * np.pi * s), formula=float(rates.gg(rs, m))))
    return dict(gauge_leak=float(leak), fusion=fusion)


def amplitude(p, flav, c, mass=None):
    """Tree four-point amplitude at F = 1 from L = -(dn)^2 - (c/2)[(dn.dn)^2 - (d_m n.d_n n)^2] - m^2 |sigma|^2, n = (sqrt(1 - x^2), x), fields scaled to unit kinetic term.
    p: four incoming momenta (metric + - - -), flav: four flavour vectors in R^3 or C^3. Sum over all ways to put the four waves into the four slots."""
    r = np.zeros((), complex)
    d = [-1j * v for v in p]
    dd = lambda a, b: dot(d[a], d[b])
    ff = lambda a, b: (flav[a] * flav[b]).sum()
    for a, b, e, g in itertools.permutations(range(4)):
        # (d n0)^2 at fourth order = (x.dx)^2 ; signature: L_kin = + d_m n . d^m n with (+ - - -)
        r += ff(a, b) * ff(e, g) * dd(b, g)
        # four derivatives: the metric enters squared, so the coefficient is -c/2 in either signature (positive static energy for c > 0)
        r += -c / 2 * (ff(a, b) * dd(a, b) * ff(e, g) * dd(e, g) - ff(a, b) * ff(e, g) * dd(a, e) * dd(b, g))
    return r / 4                                                      # each field carries 1/sqrt(2)


def scatter(s, z, fin, fout, c, m=0.):
    E = np.sqrt(s) / 2
    k = np.sqrt(max(E * E - m * m, 0))
    p = [np.array([E, 0, 0, k]), np.array([E, 0, 0, -k]), -np.array([E, k * np.sqrt(1 - z * z), 0, k * z]), -np.array([E, -k * np.sqrt(1 - z * z), 0, -k * z])]
    return amplitude(p, [*fin, *fout], c)


def wave(s, c, I, J, m=0.):
    """Isospin partial wave of three massless Goldstone fields (identical-particle factor 1/2 as usual)."""
    x, w = leggauss(8)
    P = [1., x, (3 * x * x - 1) / 2][J] * np.ones(8)
    e = np.eye(3)
    val = []
    for z in x:
        A = lambda i, j, k, l: scatter(s, z, (e[i], e[j]), (e[k], e[l]), c)
        S, T, U = A(0, 0, 1, 1), A(0, 1, 0, 1), A(0, 1, 1, 0)
        val.append({0: 3 * S + T + U, 1: T - U, 2: T + U}[I].real)
    return float((w * P * val).sum() / (64 * np.pi))


def quadratic(f, at=(5., 9., 14., 20.)):
    """A tree wave of this action is a polynomial of second degree in s: three values fix it, the fourth checks it."""
    v = [f(x) for x in at]
    k = np.polyfit(at[:3], v[:3], 2)
    assert abs(np.polyval(k, at[3]) - v[3]) < 1e-9 * (1 + abs(v[3]))
    return k


def cutoff(k, flux=lambda s: 1., lo=.3, hi=40.):
    es = np.geomspace(lo, hi, 4000)
    y = np.array([abs(np.polyval(k, x * x)) * flux(x * x) for x in es])
    i = int(np.argmax(y >= .5))
    return float(brentq(lambda x: abs(np.polyval(k, x * x)) * flux(x * x) - .5, es[i - 1], es[i])) if y[i] >= .5 else np.inf


def goldstones(cs=(0., .0188, .045, .2)):
    rows = []
    for c in cs:
        v = {f"{I}{J}": cutoff(quadratic(lambda s: wave(s, c, I, J))) for I, J in ((0, 0), (1, 1), (2, 0), (0, 2), (2, 2))}
        rows.append(dict(c=c, independent=min(v.values()), frozen=vertices.reach(c), channels={k: (a if np.isfinite(a) else None) for k, a in v.items()}))
    return rows


def massive(c, m):
    """sigma+ sigma- -> sigma+ sigma-, J = 0, energy where the wave (with its flux factor) reaches 1/2: mass kept against mass dropped. m in units of F."""
    p, a = np.array([0, 1, 1j]) / np.sqrt(2), np.array([0, 1, -1j]) / np.sqrt(2)
    x, w = leggauss(8)

    def f(s, mm):
        return float((w * [scatter(s, z, (p, a), (a, p), c, mm).real for z in x]).sum() / (32 * np.pi))
    at = tuple(4 * m * m + v for v in (5., 9., 14., 20.))
    flux = lambda s: np.sqrt(max(1 - 4 * m * m / s, 0.))
    return dict(c=c, m=m, with_mass=cutoff(quadratic(lambda s: f(s, m), at), flux), without=cutoff(quadratic(lambda s: f(s, 0.))))


OFFICIAL = {100: 97.79, 200: 8.372, 300: 1.746, 400: .5221, 500: .1901, 600: .07829}      # fb, one right-handed slepton, NLO+NLL, 13 TeV


def table(P):
    return [dict(m=m, official_fb=v, leading_order_fb=[1e3 * rates.pp(p, 13000., m) for p in P], ratio=[v / (1e3 * rates.pp(p, 13000., m)) for p in P]) for m, v in OFFICIAL.items()]


def window(p, rs, m, rr=(2.5, 3., 4., 5., 6.), n=160):
    """Share of the leading-order rate with pair mass below r m."""
    full = rates.pp(p, rs, m)
    S = rs ** 2
    u, w = leggauss(48)
    out = {}
    for r in rr:
        M = m * (2 + (r - 2) * (u + 1) / 2)
        val = 0.
        for a, wa in zip(M, w * m * (r - 2) / 2):
            tau = a * a / S
            Y = -np.log(tau) / 2
            uu, ww = leggauss(60)
            y = uu * Y
            x1, x2 = np.sqrt(tau) * np.exp(y), np.sqrt(tau) * np.exp(-y)
            lum = 0.
            for f, (Qf, T3) in rates.QUARK.items():
                lum = lum + (p(f, x1, a) * p(-f, x2, a) + p(-f, x1, a) * p(f, x2, a)) * rates.amp2(Qf, T3, 1., a * a)
            b = np.sqrt(max(1 - 4 * m * m / a ** 2, 0))
            val += wa * 2 / a * Y * float((ww * lum).sum()) * rates.GEV2_PB * np.pi * rates.alpha(a) ** 2 * b ** 3 / (9 * a * a)
        out[str(r)] = val / full
    return out


def main(out, *pdfs):
    P = [rates.PDF(p) for p in pdfs]
    sp = []
    for rs, m, Qf, T3, col in ((3000., 600., -1., -.5, 1), (365., 100., -1., -.5, 1), (1500., 510., 2 / 3, .5, 3), (1500., 510., -1 / 3, -.5, 3)):
        b = np.sqrt(1 - 4 * m * m / rs ** 2)
        f = rates.GEV2_PB * np.pi * rates.alpha(rs) ** 2 * b ** 3 / (3 * rs ** 2) * rates.amp2(Qf, T3, 1., rs ** 2) / col
        sp.append(dict(rs=rs, m=m, Q=Qf, spinors_pb=float(spinors(rs, m, Qf, T3, 1., col)), formula_pb=float(f)))
    r = dict(spinors=sp, photons=photons(np.random.default_rng(1)), unitarity=goldstones(), massive=[massive(.045, 5.99), massive(.0188, .27), massive(.0315, 4.4)],
             official="LHC SUSY Cross Section Working Group, SUSYCrossSections13TeVslepslep, PDF4LHC15, NLO+NLL, 2 to 4 percent", slepton_table=table(P),
             window={f"{rs / 1000:g} TeV, m = {m:g}": window(P[0], rs, m) for rs, m in ((13000., 510.), (14000., 900.), (100000., 5000.))}, pdf_sha256=[p.sha for p in P])
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:])
    for k, v in r.items():
        print(k, *(v if isinstance(v, list) else [v]), sep="\n   ")
