"""Figures of the closure study from stored results.  python figures.py [theory|simulation]"""
from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from observable import all_rings, k_of, load
from ring_study import OUT

FIG = OUT.parent / "figures"
BLUE, ORANGE, AQUA, INK, GRID, SOFT = "#257de0", "#f47230", "#00b894", "#333333", "#e6e6e6", "#777777"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left"})


def save(f, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for e in ("pdf", "png"):
        f.savefig(FIG / f"{name}.{e}", dpi=200, bbox_inches="tight")
    plt.close(f)


def modes():
    f = plt.figure(figsize=(10.5, 3.9))
    t = np.linspace(0, 2 * np.pi, 400)
    a = f.add_axes([.0, .02, .42, .9], projection="3d")
    a.plot(np.cos(t), np.sin(t), 0 * t, color="#bbbbbb", lw=2)
    for p, c, z in ((2, BLUE, 0.), (3, ORANGE, 0.)):
        a.plot(np.cos(t), np.sin(t), .32 * np.cos(p * t) + z, color=c, lw=3, label=f"p = {p}")
    a.plot([], [], color="#bbbbbb", lw=2, label="At rest")
    a.set_box_aspect((1, 1, .5)); a.set_axis_off(); a.view_init(28, -60); a.set_zlim(-.5, .5)
    a.legend(loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.02))
    a.set_title("Bending of the ring out of its plane (enlarged)", loc="center", y=.98)
    b = f.add_axes([.52, .15, .46, .74])
    R = all_rings()
    for c, col, mk, lab in (("a", BLUE, "o", "A = 4, norm 998 per turn"), ("c", AQUA, "s", "A = 4, norm 1150"), ("b", ORANGE, "^", "A = 1, norm 509")):
        r = sorted((x for x in R if x["case"] == c), key=lambda x: x["n"])
        b.plot([1e3 / x["R"] ** 2 for x in r], [(x["out"][1] / x["out"][0]) ** .5 for x in r], color=col, marker=mk, ms=7, lw=2, label=lab)
    b.axhline(6 ** .5, color=INK, lw=1, ls=(0, (4, 3)))
    b.text(2.05, 6 ** .5 + .006, "√6, limit of a large ring", ha="right", va="bottom")
    b.set_xlim(0, 2.1); b.set_ylim(2.1, 2.5)
    b.set_xlabel("1000 / R²  (R in units of 1/k$_s$; large rings at the left)"); b.set_ylabel("Frequency ratio ω₃ / ω₂")
    b.set_title("No net current: the ratio rises to √6"); b.legend(frameon=False, loc="lower left")
    save(f, "fig1_modes")


def current():
    f, a = plt.subplots(figsize=(7.2, 4.1))
    Sh = json.loads((OUT / "tubes.json").read_text())[0]
    c = load("current_40")
    r2 = next(x for x in load("rings_a2") if x["n"] == 40)
    G = np.r_[np.linspace(0, .01, 40), np.geomspace(.01, 1, 160)]
    S, P1 = Sh["S"], c["mu"] * c["q"]
    def roots(l, lam):
        b, d = P1 * G * l / c["R"] / S, np.array(lam)
        return (np.sqrt(b * b / 4 + d) - b / 2), (np.sqrt(b * b / 4 + d) + b / 2)
    s2, f2 = roots(2, r2["out"][0]); s3, f3 = roots(3, r2["out"][1])
    for y, col, lab, key in ((s3 / s2, ORANGE, "Slow mode", "slow"), (np.sqrt(s3 * f3 / s2 / f2), INK, "Geometric mean of the two", "product"), (f3 / f2, BLUE, "Fast mode", "fast")):
        a.plot(G, y, color=col, lw=2)
        g = [(x["G"], sorted(map(abs, x["l2"])), sorted(map(abs, x["l3"]))) for x in c["rows"]]
        v = [dict(slow=q[0] / p[0], fast=q[1] / p[1], product=(q[0] * q[1] / p[0] / p[1]) ** .5)[key] for _, p, q in g]
        a.plot([x[0] for x in g], v, "o", color=col, ms=7, mec="white", mew=1.5)
        a.text(1.15, y[-1], lab, va="center", color=INK)
    a.set_xscale("symlog", linthresh=.01, linscale=.6); a.set_xticks([0, 1e-2, 1e-1, 1], ["0", "0.01", "0.1", "1"]); a.minorticks_off(); a.set_xlim(-6e-4, 1.1); a.set_ylim(1.2, 4.3)
    a.set_xlabel("G, the strength of the first-order part of the time law"); a.set_ylabel("Frequency ratio ω₃ / ω₂")
    a.set_title("The time law decides the ratio\n" + f"One ring, 40 turns. Range 1.5 to 4, or k = {k_of(1.5):.1f} down to {k_of(4):.1f}")
    a.plot([], [], color=SOFT, lw=2, label="Thin-ring theory"); a.plot([], [], "o", color=SOFT, ms=7, label="Full second variation"); a.legend(frameon=False, loc="upper left")
    save(f, "fig2_time_law")


def simulation():
    import simulated as s
    from collective import pipeline
    z, R = dict(np.load(s.OUT / "histograms.npz")), json.loads((s.OUT / "result.json").read_text())
    meta = json.loads((s.OUT / "inputs.json").read_text())
    s.DY10 = (18610. / meta["dy_events"]["dy10"]) / (6077.22 / meta["dy_events"]["dy50"])
    names = dict(ss="Same-sign pairs", os_non="Opposite sign, not isolated", os="All opposite-sign pairs (historical)")
    f, ax = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    def smooth(y, n=9):
        ok = np.isfinite(y); k = np.ones(n)
        v = np.convolve(np.where(ok, y, 0), k, "same") / np.maximum(np.convolve(ok, k, "same"), 1)
        return np.where(ok, v, np.nan)
    for a, c in zip(ax, s.CHANNELS):
        h, v = (z[f"qcd_{c}"], z[f"qcd_{c}_2"]) if c != "os" else s.cocktail(z)
        n = h.sum() ** 2 / v.sum()
        sim = pipeline(h * n / h.sum())[1]
        d = np.array([pipeline(x)[1] for x in z[f"data_{c}"]])
        ok = np.isfinite(d).sum(0) > 6
        m = np.full(350, np.nan); m[ok] = np.nanmedian(d[:, ok], 0)
        a.axhline(0, color="#999999", lw=.8)
        a.plot(s.CENTERS, 100 * smooth(m), color=BLUE, lw=2, label="CMS data")
        a.plot(s.CENTERS, 100 * smooth(sim), color=ORANGE, lw=2, label="CMS simulation, no measured spectra used")
        a.set_xscale("log"); a.set_xticks([2, 5, 10, 20, 50, 100], [2, 5, 10, 20, 50, 100]); a.minorticks_off()
        a.set_xlabel("Pair mass (GeV)"); a.set_ylim(-40, 40)
        r = R[c]
        a.set_title(f"{names[c]}\nwave: data {100 * r['data_size']:.1f}%, simulation {100 * r['size']:.1f} ± {100 * r['null_sd']:.1f}%")
    ax[0].set_ylabel("Residual from the historical fit (%)"); ax[0].legend(frameon=False, loc="lower left")
    f.tight_layout(); save(f, "fig3_simulation")


if __name__ == "__main__":
    for j in sys.argv[1:] or ["theory", "simulation"]:
        [g() for g in ((modes, current) if j == "theory" else (simulation,))]
