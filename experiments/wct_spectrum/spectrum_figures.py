"""Figures of the spectral derivation from stored results.   python spectrum_figures.py"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from transitions import OUT, edge

FIG = OUT.parent / "figures"
BLUE, ORANGE, AQUA, INK, GRID, SOFT = "#257de0", "#f47230", "#00b894", "#333333", "#e6e6e6", "#777777"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left"})
load = lambda f: json.loads((OUT / f"{f}.json").read_text())


def save(f, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for e in ("pdf", "png"):
        f.savefig(FIG / f"{name}.{e}", dpi=200, bbox_inches="tight")
    plt.close(f)


def law():
    f, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.9))
    for c, col, mk, lab in (("a", BLUE, "o", "A = 4, norm 998"), ("c", AQUA, "s", "A = 4, norm 1150"), ("b", ORANGE, "^", "A = 1, norm 509")):
        r = [x for x in load("ring_law") if x["case"] == c]
        a.plot([1e3 / x["R"] ** 2 for x in r], [x["ratio32"] for x in r], mk, color=col, ms=7, label=lab)
        x = np.linspace(0, .75, 9)
        a.plot(x, 6 ** .5 * (1 + 2.5 * load(f"tube_{c}")["alpha"] * x / 1e3), color=col, lw=2)
    a.plot([], [], color=SOFT, lw=2, label="Straight-tube prediction")
    a.axhline(6 ** .5, color=INK, lw=1, ls=(0, (4, 3))); a.text(1.55, 6 ** .5 + .006, "√6", ha="right")
    a.set_xlim(0, 1.6); a.set_ylim(2.13, 2.48); a.set_xlabel("1000 / R²  (large rings at the left)"); a.set_ylabel("Frequency ratio ω₃ / ω₂"); a.legend(frameon=False, loc="lower left")
    a.set_title("Finite rings follow from the straight tube")
    d = np.genfromtxt(OUT / "evolution_0.3_1.csv", delimiter=",", names=True)
    w = json.loads((OUT.parents[1] / "2026-12-26-closure/theory/rings_a1.json").read_text())[0]["out"]
    for y, col, o, lab in (("zeta2", BLUE, w[0], "p = 2"), ("zeta3", ORANGE, w[1], "p = 3")):
        b.plot(d["time"], d[y] / .3, "o", color=col, ms=4, label=f"{lab}, 3D evolution")
        t = np.linspace(0, d["time"][-1], 600)
        b.plot(t, np.cos(o ** .5 * t) * (load("evolution_0.3_1")["fit"][lab[-1]]["amplitude"] / .3), color=col, lw=1.5, label=f"{lab}, linear spectrum")
    b.set_ylim(-1.15, 1.75); b.set_xlabel("Time (field units)"); b.set_ylabel("Out-of-plane displacement / start value"); b.legend(frameon=False, ncol=2, loc="upper center")
    b.set_title("Full nonlinear motion of a 14-turn ring")
    f.tight_layout(); save(f, "fig1_ring_law")


def conditions():
    f, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.9))
    F = {int(p): v for p, v in load("loops")["field"].items()}
    x = np.geomspace(1e-3, 1e3, 300)
    a.plot(x, ((72 + x * F[3]) / (12 + x * F[2])) ** .5, color=BLUE, lw=2)
    for y, t in ((6 ** .5, "√6"), ((F[3] / F[2]) ** .5, "1.766, self-field alone")):
        a.axhline(y, color=INK, lw=1, ls=(0, (4, 3))); a.text(1e-3 if y < 2 else 1e3, y + .012, t, ha="left" if y < 2 else "right")
    a.set_xscale("log"); a.set_ylim(1.7, 2.52); a.set_xlabel("Self-field strength χ = (eIR)² / 4πB"); a.set_ylabel("Frequency ratio ω₃ / ω₂"); a.set_title("The magnetic field of the current lowers the ratio")
    t = load("ladder")["tower"]
    e, l = np.array(t["shell"]), np.arange(61)
    for j, col, lab, mk in ((0, BLUE, "Amplitude modes", "o"), (1, ORANGE, "Phase modes", "s")):
        b.plot(np.arange(2, 7), np.array(t["direct"])[1:, j], mk, color=col, ms=7, label=f"{lab}, full calculation")
        b.plot(l[2:21], e[2:21, j], color=col, lw=2, label=f"{lab}, shell formula")
    k = np.arange(9, 21)
    b.plot(k, e[20, 0] * 6 * np.exp(-2 * t["theta"] * (k - 20)) * (k / 20.) ** -3, color=INK, lw=1, ls=(0, (4, 3)), label="Slope exp(−2θl) / l³")
    b.set_xticks([2, 5, 10, 15, 20]); b.set_yscale("log"); b.set_xlabel("Spin l of the mode"); b.set_ylabel("Distance from threshold (field units)"); b.set_title("Ball states: a geometric ladder in spin"); b.legend(frameon=False, loc="lower left")
    f.tight_layout(); save(f, "fig2_conditions")


def edges():
    f, a = plt.subplots(figsize=(7.6, 3.9))
    x = np.geomspace(.3, 14, 800)
    for p, col in ((2, BLUE), (3, ORANGE), (4, AQUA)):
        m = (p * p * (p * p - 1) / 12) ** .5
        a.plot(x, edge(x / m, p), color=col, lw=2, label=f"p = {p}, photon M{p}, ends at {m:.2f}")
    for i in range(4):
        m = 6 ** (i / 2)
        a.axvline(m, ymax=.8, color=SOFT, lw=1, ls=(0, (4, 3)))
    a.text(6 ** 1.5 * .97, .87, "equal steps of √6 (one frequency)", ha="right", color=INK, fontsize=8.5, bbox=dict(fc="white", ec="none", pad=2))
    a.set_xscale("log"); a.set_xticks([.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"]); a.minorticks_off(); a.set_ylim(0, 1.45)
    a.set_xlabel("Muon-pair mass / m₂"); a.set_ylabel("Pairs per unit of ln m (each scaled to 1)"); a.legend(frameon=False, loc="upper left", ncol=1); a.set_title("What the modes would look like in muon pairs")
    save(f, "fig3_edges")


if __name__ == "__main__":
    law(); conditions(); edges()
