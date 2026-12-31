"""Figures of the observable-completion study. Reads the audit files, writes PNG and PDF."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from finite_size import C, THIN  # noqa: E402
from photon_transitions import shape  # noqa: E402
from self_field import log_ratios  # noqa: E402

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-observable"
BLUE, ORANGE, AQUA, INK, GRID, SOFT = "#257de0", "#f47230", "#00b894", "#333333", "#e6e6e6", "#777777"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left", "legend.frameon": False})


def load(f):
    return json.loads((A / f).read_text())


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=200)
    fig.savefig(out / f"{name}.pdf")
    plt.close(fig)


def ring(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.5))
    rows = [r for r in load("theory/finite_size.json")["rows"] if r["n"] <= 14]
    x = np.linspace(0, .032, 50)
    for j, (k, col, lab) in enumerate((("2-", BLUE, "2⁻ / 2⁺"), ("3-", ORANGE, "3⁻ / 2⁺"), ("3+", AQUA, "3⁺ / 2⁺"))):
        a.plot(x, 100 * C[j] * x, color=col, lw=2)
        for (s, m), mk in (((1., .1), "o"), ((1., 1.), "s"), ((3., .1), "^")):
            p = [(1 / r["n"] ** 2, 100 * (np.log(r["ratios"][k]) - THIN[j])) for r in rows if (r["s"], r["m2"]) == (s, m)]
            a.plot(*zip(*p), mk, color=col, ms=6, mec="white", mew=1)
        a.annotate(lab, (.0325, 100 * C[j] * .0315), va="center", annotation_clip=False)
    a.set_xlim(0, .032)
    a.set_xlabel("1 / (turns)²")
    a.set_ylabel("Shift from the thin-ring ratio (%)")
    a.set_title("Level ratios of the healthy ring")
    mk = [plt.Line2D([], [], ls="", marker=m, color=SOFT, ms=6) for m in "os^"]
    a.legend(mk, ["s = 1, m² = 0.1", "s = 1, m² = 1", "s = 3, m² = 0.1"], fontsize=8, loc="lower left")
    r = load("theory/healthy_modes_10_.125.json")
    for par, col, name, mk, dx in ((1, BLUE, "in the plane", "o", -.1), (-1, ORANGE, "out of the plane", "s", .1)):
        q = [(x["p"] + dx, abs(v) ** .5) for x in r["rows"] if x["par"] == par for i, v in enumerate(x["omega2"][:2]) if v > 1e-4 and v < .1]
        b.plot(*zip(*q), mk, color=col, ms=7, mec="white", mew=1, label=name)
        z = [x["p"] + dx for x in r["rows"] if x["par"] == par and abs(x["omega2"][0]) < 1e-4]
        b.plot(z, np.zeros(len(z)), mk, color="white", mec=col, ms=7, mew=1.4, label=f"{name}, symmetry (zero)")
    b.set_xticks(range(4))
    b.set_ylim(-.01, .42)
    b.set_xlabel("Waves round the ring, p")
    b.set_ylabel("Frequency (field units)")
    b.set_title("Lowest modes, 10 turns: none unstable")
    b.legend(fontsize=8, loc="upper left")
    for p, i, name in ((0, 1, "breathing"), (1, 1, "sound"), (2, 1, "sound")):
        v = next(x for x in r["rows"] if (x["p"], x["par"]) == (p, 1))["omega2"][i] ** .5
        b.text(p - .02, v, name, fontsize=8, color=SOFT, va="center")
    save(fig, out, "fig1_healthy_ring")


def pairs(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.4))
    x = np.linspace(0, 1, 400)
    for name, kind, p, col, ls in (("2⁺", "in", 2, BLUE, "-"), ("2⁻", "out", 2, ORANGE, "-"), ("3⁻", "in", 3, BLUE, "--"), ("3⁺", "out", 3, ORANGE, "--")):
        a.plot(x, [shape(kind, p, v) for v in x], color=col, ls=ls, lw=2, label=name)
    a.set_xlabel("Pair mass / level energy")
    a.set_ylabel("Pairs per ln(mass), relative")
    a.set_title("Pair spectrum of each level")
    a.legend(title="Level", fontsize=8)
    eta, e = .2, [1, np.exp(THIN[0]), np.exp(THIN[1]), np.exp(THIN[2])]
    for v, lab, col, h in zip(e, ("2⁺", "2⁻", "3⁻", "3⁺"), (BLUE, ORANGE, BLUE, ORANGE), (1., 1., .8, .8)):
        lo, hi = v * np.exp(-eta), v * np.exp(eta)
        b.fill_between([lo, hi], [h, h], color=col, alpha=.25, lw=0)
        b.plot([lo, lo, hi, hi], [0, h, h, 0], color=col, lw=2)
        b.text(v, h + .03, lab, ha="center")
    b.set_xscale("log")
    b.set_xticks([1, 2, 3, 4], ["1", "2", "3", "4"])
    b.minorticks_off()
    b.set_ylim(0, 1.2)
    b.set_yticks([])
    b.set_xlabel("Photon energy / lowest level")
    b.set_ylabel("Photons per unit energy (arbitrary heights)")
    b.set_title("Photon boxes at fixed beam energy, rapidity 0.2")
    save(fig, out, "fig2_spectra")


def power(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.4))
    s = load("statistics/asimov.json")
    z = [3, 4, 5, 6]
    for lumi, col in ((137., BLUE), (450., ORANGE), (3000., AQUA)):
        r = next(x for x in s["existence"] if x["lumi"] == lumi and x["E"] == 5. and x["level"] == "2-")
        y = [r["pairs_needed_local"][str(k)] for k in z]
        a.plot(z, y, "o-", color=col, lw=2, ms=6, mec="white")
        a.annotate(f"{lumi:.0f} fb⁻¹", (6.1, y[-1]), va="center", annotation_clip=False)
    a.set_xticks(z)
    a.set_ylim(0, None)
    a.set_xlabel("Local significance (σ)")
    a.set_ylabel("Pairs needed")
    a.set_title("Existence of one level, LHC soft pairs")
    r = [x for x in load("theory/finite_size.json")["relation"] if x["eta"] == .1]
    q = load("theory/self_field.json")["relation"]
    n = [x["photons_per_level"] for x in r]
    for y, col, mk, lab, dy in (([x["n_unknown_z"] for x in r], BLUE, "s", "no electric charge", .07), ([x["x_1_known_5_percent"][1] for x in q], ORANGE, "o", "x known to 5%", -.07), ([x["frozen_z"] for x in r], SOFT, "^", "as frozen", -.02), ([x["x_free"][1] for x in q], AQUA, "D", "x free", 0)):
        b.plot(n, y, "-", marker=mk, color=col, lw=2, ms=6, mec="white")
        b.annotate(lab, (3500, y[-1] + dy), va="center", annotation_clip=False)
    b.axhline(5, color=INK, lw=1, ls="--")
    b.text(105, 5.03, "5σ", va="bottom")
    b.set_xscale("log")
    b.set_ylim(2.8, 5.4)
    b.set_xlabel("Photons per level")
    b.set_ylabel("Significance of the ratio test (σ)")
    b.set_title("The ratio test, one ring, photon boxes")
    save(fig, out, "fig3_power")


def curve(out):
    fig, a = plt.subplots(figsize=(5.6, 3.6))
    x = np.geomspace(.003, 100, 300)
    y = np.exp(log_ratios(x))
    for j, (col, lab) in enumerate(((BLUE, "2⁻ / 2⁺"), (ORANGE, "3⁻ / 2⁺"), (AQUA, "3⁺ / 2⁺"))):
        a.plot(x, y[:, j], color=col, lw=2)
        a.annotate(lab, (120, y[-1, j] + (.05 if j == 2 else -.05 if j == 1 else 0)), va="center", annotation_clip=False)
        a.plot(.003, np.exp(THIN[j]), "o", color=col, ms=7, mec="white", clip_on=False, zorder=4)
    a.axvspan(.2, 100, color=GRID, alpha=.5, lw=0)
    a.text(.23, 3.28, "wave quanta of unit charge,\n10 turns or more", fontsize=8, color=SOFT, va="top")
    a.text(.0036, 3.28, "dots: Protocol F as frozen", fontsize=8, color=SOFT, va="top")
    a.set_xscale("log")
    a.set_xlim(.003, 100)
    a.set_ylim(.9, 3.35)
    a.set_xlabel("Self-field strength x = I²R² / 4πB")
    a.set_ylabel("Level energy / lowest level")
    a.set_title("The ring's own field moves the levels")
    save(fig, out, "fig5_self_field")


def tests(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.4))
    f = load("empirical/momentum_f1.json")["resonances"]
    for i, (k, lab) in enumerate((("z", "Z"), ("upsilon", "Υ(1S)"), ("jpsi", "J/ψ"))):
        a.plot(1, i, "o", color=BLUE, ms=7, mec="white", zorder=3)
        a.text(.95, i, f"{lab}   ± {f[k]['error']:.0e}", ha="right", va="center")
    kin = load("theory/kinetic_metrics.json")["tube"]
    y = 3.2
    for c in kin:
        for key, mk in (("c2_out", "s"), ("c2_along", "^")):
            a.plot(c[key], y, mk, color=ORANGE, ms=6, mec="white")
    a.text(.27, 3.55, "computed bare rings", ha="center")
    a.axvline(1, color=SOFT, lw=1, ls="--")
    a.set_xlim(-.05, 1.12)
    a.set_ylim(-.6, 4)
    a.set_yticks([])
    a.set_xlabel("κ in E² = M² + κp² (light: 1)")
    a.set_title("F1: known resonances are not bare states")
    r = load("empirical/pair_limits_f2.json")["rows"]
    for lev, col in (("2+", BLUE), ("2-", ORANGE)):
        q = [x for x in r if x["level"] == lev]
        b.plot([x["end_point"] for x in q], [x["limit_pairs"] for x in q], "-", color=col, lw=2, label=f"{lev[0]}{'⁺' if lev[1] == '+' else '⁻'} observed")
        b.plot([x["end_point"] for x in q], [x["expected"] for x in q], "--", color=col, lw=1.4, label=f"{lev[0]}{'⁺' if lev[1] == '+' else '⁻'} expected")
    b.set_xscale("log")
    b.set_xticks([3, 5, 10, 20, 40], ["3", "5", "10", "20", "40"])
    b.minorticks_off()
    b.set_ylim(0, None)
    b.set_xlabel("End point of the level (GeV)")
    b.set_ylabel("Pairs, 95% CLs upper limit")
    b.set_title("F2: limits, not blind")
    b.legend(fontsize=8, loc="lower right")
    save(fig, out, "fig4_tests")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for g in (ring, pairs, power, tests, curve):
        g(out)
