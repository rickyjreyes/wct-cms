"""Figures 6 to 8 of Protocol C from the stored evaluation.  python figures_c.py [PAPER.txt]"""
from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.chebyshev import chebvander

from collective import fitted, pipeline, reweighted, total
from constrained import CENTERS
from protocol_c import AUDIT, HISTORICAL, SYSTEMATIC, planes
from spectra import OMEGA, PHASE

BLUE, ORANGE, AQUA, INK, GRID = "#257de0", "#f47230", "#00b894", "#333333", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True})
LABELS = [f"{p}{i:02d}" for p in "HG" for i in range(6, 12)]
R = json.loads((AUDIT / "validation/result.json").read_text())


def save(f, name):
    for e in ("pdf", "png"):
        f.savefig(AUDIT / f"figures/{name}.{e}", dpi=200, bbox_inches="tight")
    plt.close(f)


def curves(Z, sign):
    N = total(Z, sign)
    p, _ = fitted(N)
    a, b = [], []
    for z in Z:
        w, h, _ = reweighted(z[f"{sign}_key"], z[f"{sign}_n"], N, p.full(), p.use)
        a.append(pipeline(h)[1]); b.append(pipeline(w)[1])

    def med(x):
        out, ok = np.full(x.shape[1], np.nan), np.isfinite(x).sum(0) > 6
        out[ok] = 100 * np.nanmedian(x[:, ok], 0)
        return out
    return med(np.array(a)), med(np.array(b))


def smooth(y, n=5):
    ok = np.isfinite(y)
    k = np.ones(n)
    s = np.convolve(np.where(ok, y, 0), k, "same") / np.maximum(np.convolve(ok, k, "same"), 1)
    return np.where(ok, s, np.nan)


def residuals():
    Z = planes(AUDIT / "validation/plane", LABELS)
    f, ax = plt.subplots(1, 3, figsize=(11.5, 3.5), gridspec_kw=dict(width_ratios=[1.25, 1.25, 1]))
    for a, sign, t in ((ax[0], "ss", "Same-sign pairs"), (ax[1], "os", "Opposite-sign pairs (historical selection)")):
        d, m = curves(Z, sign)
        a.plot(CENTERS, smooth(d), color=BLUE, lw=2, label="Data")
        a.plot(CENTERS, smooth(m), color=ORANGE, lw=2, ls=(0, (4, 2)), label="Fit without mass structure")
        a.set_xscale("log"); a.set_xticks([2, 5, 10, 20, 50, 100], [2, 5, 10, 20, 50, 100]); a.minorticks_off()
        a.set_title(t, fontsize=9.5, loc="left"); a.set_xlabel("Pair mass (GeV)"); a.set_ylim(-55, 65)
    ax[0].set_ylabel("Residual of the degree-7 fit (%)"); ax[0].legend(frameon=False, loc="upper right", fontsize=8.5)
    a = ax[2]
    for i, (k, t) in enumerate((("same_sign", "Same sign"), ("opposite_sign", "Opposite sign"), ("opposite_sign_non_isolated", "Opposite sign,\nnot isolated"))):
        for j, v in enumerate(R[k]["variants"]):
            a.errorbar(i + (j - 7) * 0.045, 100 * v["locked"], 100 * np.hypot(v["error"], SYSTEMATIC), fmt="o", ms=3.5, color=BLUE, elinewidth=1)
    a.axhline(100 * HISTORICAL, color=ORANGE, lw=2); a.text(2.45, 100 * HISTORICAL + 0.4, "Historical residual", ha="right", va="bottom", fontsize=8.5)
    a.axhline(0, color=INK, lw=0.8); a.set_xticks(range(3), ["Same sign", "Opposite sign", "Opposite sign,\nnot isolated"]); a.grid(axis="x", visible=False)
    a.set_ylabel("Mass wave at k = 7.026 (%)"); a.set_ylim(-9, 16); a.set_title("15 fits per sample", fontsize=9.5, loc="left")
    f.tight_layout(); save(f, "fig6_full_selection")


def prediction():
    f, ax = plt.subplots(1, 2, figsize=(10.5, 3.5))
    short = {"vortex loop (binormal flow)": "vortex loop, √6", "circular quarkonium (Protocol A)": "circular quarkonium"}
    for a, k, t in ((ax[0], "full_selection", "Historical selection"), (ax[1], "isolated", "Isolated pairs")):
        r = R["predictive"][k]
        a.plot(r["controls"]["k"], r["controls"]["gain"], color=BLUE, lw=2, label="Any frequency")
        c = r["candidates"]
        a.plot([v["k"] for v in c.values()], [v["gain"] for v in c.values()], "o", ms=7, color=ORANGE, mec="white", mew=1.2, label="Frequencies of the geometries")
        for n, l in short.items():
            inside = k == "full_selection" and "vortex" in n
            a.annotate(l.replace("vortex loop, ", "vortex\nloop, ") if inside else l, (c[n]["k"], c[n]["gain"]), xytext=(10, -12) if inside else (9, 6), textcoords="offset points", fontsize=8, va="center")
        a.axhline(0, color=INK, lw=0.8); a.set_xlabel("Frequency k in ln m"); a.set_title(t, fontsize=9.5, loc="left")
    ax[0].set_ylabel("χ² gain in the new files (scaled)"); ax[1].legend(frameon=False, fontsize=8.5)
    f.tight_layout(); save(f, "fig7_prediction")


def cross_section(paper):
    import crosssection as cs
    f, ax = plt.subplots(1, 2, figsize=(10.5, 3.4), sharey=True)
    for a, ch, t in ((ax[0], "mu", "Dimuon (opened earlier, development)"), (ax[1], "e", "Dielectron (frozen test)")):
        lo, hi, v, rel = cs.measured(paper, ch)
        u = cs.select(lo, hi, True)
        lo, hi, v, rel = lo[u], hi[u], v[u], rel[u]
        q = cs.analyse(lo, hi, v, rel, 2, ch, z=True)
        T = cs.Theory(ch)
        th, _, et = T(lo, hi, q["ratio"])
        x = np.log(np.sqrt(lo * hi)); P = chebvander(2 * (x - x[0]) / (x[-1] - x[0]) - 1, 2); s = np.hypot(rel, et)
        y = np.log(v / th); b = np.linalg.lstsq(P / s[:, None], y / s, rcond=None)[0]
        g = 1 + HISTORICAL * np.cos(OMEGA * np.log(T.m) - PHASE)
        w = np.log(T(lo, hi, q["ratio"], g)[0] / th); w = w - P @ np.linalg.lstsq(P / s[:, None], w / s, rcond=None)[0]
        m = np.exp(x)
        a.errorbar(m, 100 * (y - P @ b), 100 * s, fmt="o", ms=5, color=BLUE, elinewidth=1.2, label="Measured / dressed simulation")
        a.plot(m, 100 * w, color=ORANGE, lw=2, label="Wave of 12.3%, background refitted")
        a.axhline(0, color=INK, lw=0.8); a.set_xscale("log"); a.set_xticks([15, 20, 30, 50, 100], [15, 20, 30, 50, 100]); a.minorticks_off()
        a.set_xlabel("Pair mass (GeV)"); a.set_title(t, fontsize=9.5, loc="left")
    ax[0].set_ylabel("Residual (%)"); ax[0].legend(frameon=False, fontsize=8.5, loc="lower right")
    f.tight_layout(); save(f, "fig8_dressed_cross_section")


if __name__ == "__main__":
    residuals(); prediction()
    if len(sys.argv) > 1:
        cross_section(sys.argv[1])
