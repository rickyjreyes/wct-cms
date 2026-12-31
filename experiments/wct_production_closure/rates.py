"""Pair production of the wave's own charged quantum: absolute cross sections with no free coupling, and expected events.

sigma is an electroweak singlet of hypercharge q (the only embedding of 'the phase of sigma is electromagnetic' that adds no other field); photon only is
also given. Leading order; next order in QCD multiplies Drell-Yan by K = 1.15 to 1.25 at these masses (K = 1.2 +- 0.1 used). Parton distributions: LHAPDF
grid files given on the command line (not stored in the repository; hashes in the output).
  hadrons: sigma-hat = pi alpha^2 beta^3 (|A_L|^2 + |A_R|^2)/(18 s), A = Q q + g_f g_S/(s_w^2 c_w^2) s/(s - M_Z^2)
  e+e-:    3 x the same with Q = -1;  photons: vertices.py
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

GEV2_PB = 3.893794e8
SW2, MZ, GZ = .2312, 91.188, 2.4955


def alpha(Q):
    """Running fine-structure constant, one loop from 1/127.95 at M_Z with the five light quarks and leptons (top added above 2 m_t)."""
    b = (20 / 3 * 1. + 0) / (3 * np.pi)                               # sum N Q^2 = 3 leptons + 3 x (3 x 1/9 + 2 x 4/9) = 20/3
    return 1 / (127.95 - b * 2 * np.log(np.maximum(Q, 1.) / MZ) - np.where(Q > 345., 4 / 3 / (3 * np.pi) * 2 * np.log(np.maximum(Q, 345.) / 345.), 0))


class PDF:
    def __init__(self, path):
        raw = Path(path).read_bytes()
        self.sha = hashlib.sha256(raw).hexdigest()
        self.name = Path(path).parent.name
        blocks = raw.decode().split("---")[1:-1]
        self.part = []
        for b in blocks:
            L = b.strip().split("\n")
            x, q, fl = (np.array(L[i].split(), float) for i in range(3))
            v = np.array(" ".join(L[3:]).split(), float).reshape(len(x), len(q), len(fl))
            self.part.append((q[0], q[-1], {int(f): RectBivariateSpline(np.log(x), np.log(q), v[:, :, i], kx=3, ky=min(3, len(q) - 1)) for i, f in enumerate(fl)}))

    def __call__(self, f, x, Q):
        """x times the density."""
        for lo, hi, d in self.part:
            if lo <= Q <= hi * (1 + 1e-9):
                return np.maximum(d[f].ev(np.log(x), np.log(Q)), 0)
        raise ValueError(Q)


def amp2(Qf, T3, q, s, photon_only=False):
    out = 0
    for t in (T3, 0.):
        A = Qf * q + 0j
        if not photon_only:
            A = A + (t - Qf * SW2) * (-q * SW2) / (SW2 * (1 - SW2)) * s / (s - MZ ** 2 + 1j * MZ * GZ)
        out = out + np.abs(A) ** 2
    return out / 2


def ee(rs, m, q=1., photon_only=False):
    """pb"""
    s = rs ** 2
    b = np.sqrt(np.maximum(1 - 4 * m * m / s, 0))
    return GEV2_PB * np.pi * alpha(rs) ** 2 * b ** 3 / (3 * s) * amp2(-1., -.5, q, s, photon_only)


def mumu(rs, m, q=1.):
    return ee(rs, m, q)


def gg(rs, m, q=1., al=1 / 137.036):
    s = rs ** 2
    b = np.sqrt(np.maximum(1 - 4 * m * m / s, 1e-15))
    return GEV2_PB * 2 * np.pi * al ** 2 * q ** 4 / s * (b * (2 - b * b) - (1 - b ** 4) * np.arctanh(np.minimum(b, 1 - 1e-15)))


QUARK = {1: (-1 / 3, -.5), 2: (2 / 3, .5), 3: (-1 / 3, -.5), 4: (2 / 3, .5), 5: (-1 / 3, -.5)}


def pp(pdf, rs, m, q=1., mu=1., photon_only=False, eta_max=None, n=160):
    """pb, leading order, factorisation scale mu * M(pair). eta_max keeps pairs with both scalars inside |eta| (needs the sin^2 distribution)."""
    S = rs ** 2
    t0 = 4 * m * m / S
    if t0 >= 1:
        return 0.
    u, w = np.polynomial.legendre.leggauss(n)
    lt = np.log(t0) * (1 - (u + 1) / 2)                               # ln tau from ln t0 to 0
    out = 0.
    for a, wa in zip(lt, w * -np.log(t0) / 2):
        tau = np.exp(a)
        M = np.sqrt(tau * S)
        b = np.sqrt(max(1 - 4 * m * m / M ** 2, 0))
        y = -a / 2 * u
        wy = w * -a / 2
        x1, x2 = np.exp(a / 2 + y), np.exp(a / 2 - y)
        ok = (x1 < 1) & (x2 < 1)
        lum = 0
        Q = min(mu * M, pdf.part[-1][1])
        for f, (Qf, T3) in QUARK.items():
            L = np.where(ok, pdf(f, np.minimum(x1, .999999), Q) * pdf(-f, np.minimum(x2, .999999), Q) + pdf(-f, np.minimum(x1, .999999), Q) * pdf(f, np.minimum(x2, .999999), Q), 0)
            lum = lum + L * amp2(Qf, T3, q, M ** 2, photon_only)
        if eta_max is not None:
            c = u[None, :]                                            # cos theta*, weight (3/4) sin^2
            pz, pt = b * c, b * np.sqrt(1 - c * c)
            keep = np.ones((n, n))
            for sg in (1, -1):
                yy = np.arctanh(np.clip(sg * pz, -.9999999, .9999999)) + y[:, None]
                mt = np.sqrt(np.maximum(1 - pz ** 2, 1e-12))
                eta = np.arcsinh(mt * np.sinh(yy) / np.maximum(pt, 1e-9))
                keep *= np.abs(eta) < eta_max
            lum = lum * (keep * .75 * (1 - c * c) * w[None, :]).sum(1)
        out += wa * float((wy * lum).sum()) * np.pi * alpha(M) ** 2 * b ** 3 / (9 * M ** 2)
    return GEV2_PB * out


MACHINES = [                                                          # name, kind, energy GeV, integrated luminosity in inverse fb
    ("LHC Run 2+3", "pp", 13600., 450.), ("HL-LHC", "pp", 14000., 3000.), ("FCC-hh", "pp", 100000., 30000.),
    ("FCC-ee 365", "ee", 365., 2700.), ("ILC 500", "ee", 500., 4000.), ("linear collider 1 TeV", "ee", 1000., 8000.), ("CLIC 3 TeV", "ee", 3000., 5000.), ("muon collider 10 TeV", "ee", 10000., 10000.)]


def main(out, *pdfs):
    P = [PDF(p) for p in pdfs]
    r = dict(pdf={p.name: p.sha for p in P}, table=[], ee=[], checks={})
    for m in (100., 200., 300., 400., 500., 600., 800., 1000., 1500., 2000., 3000., 4000., 6000.):
        row = dict(m=m)
        for name, kind, rs, L in MACHINES:
            if kind == "pp":
                v = [pp(p, rs, m, n=70) for p in P]
                lo, hi = (pp(P[0], rs, m, mu=k, n=70) for k in (.5, 2.))
                row[name] = dict(fb=1e3 * v[0], other_pdf_fb=[1e3 * x for x in v[1:]], scale_fb=[1e3 * lo, 1e3 * hi], photon_only_fb=1e3 * pp(P[0], rs, m, photon_only=True, n=70), pairs=1.2 * 1e3 * v[0] * L)
            else:
                row[name] = dict(fb=1e3 * float(ee(rs, m)), pairs=1e3 * float(ee(rs, m)) * L)
        r["table"].append(row)
    r["checks"]["13 TeV"] = {str(m): 1e3 * pp(P[0], 13000., float(m), n=90) for m in (100, 300, 510, 520)}
    r["checks"]["quadrature"] = [pp(P[0], 13000., 500., n=k) for k in (40, 70, 140)]
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:])
    print(r["pdf"], r["checks"])
    for x in r["table"]:
        print(int(x["m"]), {k[:12]: ["%.3g" % v["fb"], "%.3g" % v["pairs"]] for k, v in x.items() if k != "m"})
