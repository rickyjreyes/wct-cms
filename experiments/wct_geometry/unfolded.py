"""Test on the published CMS cross section d sigma/dm (13 TeV, dimuon channel, Table 3 of arXiv:1812.10529; unfolded, corrected for
acceptance, efficiency and photon radiation).  python unfolded.py PAPER.txt     (text from `pdftotext -layout`)

ln sigma_i = ln T_i + P_d(ln m_i) + e_c g_c,i + e_s g_s,i ;  T: Drell-Yan at the hard-process level of the CMS simulation (lhe.npz)
Errors: published total error per bin, taken as uncorrelated, plus the rounding of the two printed digits.
"""
from __future__ import annotations

import re
import sys

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.stats import chi2

from constrained import XSEC
from spectra import OMEGA, PHASE, ROOT

NUMBER = r"(\d\.\d) × 10(−?\d?)"


def table3(text):
    """Rows (low, high, value, stat, exp, theo, total)"""
    part = text[text.index("Table 3: Summary of the measured values"):text.index("Table 4: Summary of the measured values")]
    rows = []
    for line in part.split("\n"):
        m = re.match(r"\s*(\d+)–(\d+)\s", line)
        v = re.findall(NUMBER, line)
        if m and len(v) == 5:
            rows.append([float(m[1]), float(m[2])] + [float(a) * 10.0 ** (int(b.replace("−", "-")) if b else 1) for a, b in v])
    return np.array(rows), part


def theory(lo, hi, extra=None):
    """Hard-process Drell-Yan in the bins; extra(m) multiplies the integrand"""
    with np.load(ROOT / "audit/2026-12-26-geometry/histograms/lhe.npz") as z:
        E, h10, h50, n10, n50 = z["edges"], z["dy10"], z["dy50"], float(z["n10"]), float(z["n50"])
    h = h10 * XSEC["dy10"] / n10 + h50 * XSEC["dy50"] / n50
    e2 = h10 * (XSEC["dy10"] / n10) ** 2 + h50 * (XSEC["dy50"] / n50) ** 2
    m = np.sqrt(E[1:] * E[:-1])
    w = np.ones(len(m)) if extra is None else extra(m)
    C, V = np.r_[0, np.cumsum(h * w)], np.r_[0, np.cumsum(e2)]
    at = lambda F, x: np.interp(np.log(x), np.log(E), F)
    s = at(C, hi) - at(C, lo)
    return s / (hi - lo), np.sqrt(at(V, hi) - at(V, lo)) / s


def analyse(lo, hi, value, rel, degree, k=OMEGA, phase=PHASE):
    use = (lo >= 15) & (hi <= 120) & ((hi <= 80) | (lo >= 100))
    lo, hi, value, rel = lo[use], hi[use], value[use], rel[use]
    T, et = theory(lo, hi)
    g = np.array([theory(lo, hi, f)[0] / T for f in (lambda m: np.cos(k * np.log(m) - phase), lambda m: np.sin(k * np.log(m) - phase))]).T
    x = np.log(np.sqrt(lo * hi))
    P = chebvander(2 * (x - x[0]) / (x[-1] - x[0]) - 1, degree)
    s = np.hypot(rel, et)
    y = np.log(value / T) / s
    out = dict(degree=degree, bins=int(use.sum()))
    r0 = y - P / s[:, None] @ np.linalg.lstsq(P / s[:, None], y, rcond=None)[0]
    out["chi2"], out["ndf"] = float(r0 @ r0), len(y) - degree - 1
    out["p"] = float(chi2.sf(out["chi2"], out["ndf"]))
    for name, G in (("locked", g[:, :1]), ("free", g)):
        A = np.c_[P, G] / s[:, None]
        C = np.linalg.inv(A.T @ A)
        b = C @ A.T @ y
        out[name], out[name + "_error"] = b[degree + 1:].tolist(), np.sqrt(np.diag(C))[degree + 1:].tolist()
        out[name + "_gain"] = float(out["chi2"] - np.sum((y - A @ b) ** 2))
    out["residual_percent"] = (100 * r0 * s).round(2).tolist()
    return out


def run(path):
    t, _ = table3(open(path, encoding="utf-8").read())
    lo, hi, v, total = t[:, 0], t[:, 1], t[:, 2], t[:, 6]
    rounding = 0.1 / np.sqrt(12) / (v / 10 ** np.floor(np.log10(v) + 1e-9))
    rel = np.hypot(total / v, rounding)
    return dict(rows=len(t), relative_error=rel.round(4).tolist(), fits=[analyse(lo, hi, v, rel, d) for d in (1, 2, 3)])


if __name__ == "__main__":
    import json
    print(json.dumps(run(sys.argv[1]), indent=1))
