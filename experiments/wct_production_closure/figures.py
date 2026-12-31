"""Figures of the production and electromagnetic closure study. Reads the audit files, writes PNG and PDF."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from energy_bound import per_turn  # noqa: E402
from rates import ee  # noqa: E402

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"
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


def production(out):
    """Absolute pair rate of the charged quantum, and where ring pairs start."""
    t = load("production/pair_rates.json")["table"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.6), gridspec_kw=dict(width_ratios=[1.15, 1]))
    m = np.array([r["m"] for r in t])
    for k, col in (("LHC Run 2+3", BLUE), ("FCC-hh", AQUA)):
        y = np.array([r[k]["fb"] * 1.02 for r in t])
        a.plot(m[y > 1e-6], y[y > 1e-6], color=col, lw=2)
    x = np.r_[np.linspace(100, 1400, 60), np.linspace(1405, 1499.9, 80)]
    a.plot(x, 1e3 * ee(3000., x), color=ORANGE, lw=2)
    for x0, y0, lab in ((190, .16, "pp, 13.6 TeV"), (1900, .12, "pp, 100 TeV"), (105, 1.3, "e⁺e⁻, 3 TeV")):
        a.text(x0, y0, lab, fontsize=8)
    a.axvspan(90, 500, color="#eeeeee", lw=0)
    a.text(100, 2.2e-4, "excluded\n(published CMS limit)", fontsize=8, color=SOFT)
    a.set(xscale="log", yscale="log", ylim=(1e-4, 3e3), xlim=(95, 6500), xlabel="mass m of the charged quantum (GeV)", ylabel="σ⁺σ⁻ cross-section (fb)", title="Leading order, charge 1; needs cutoff ≳ 4m")
    a.set_xticks([100, 300, 1000, 3000], ["100", "300", "1000", "3000"])
    n = np.arange(1, 13)
    w = next(r for r in load("production/applicability.json")["rows"] if r["k"] == 4)
    b.plot(n, w["sampled_threshold_per_turn"] / 1e3 * n, "o", color=BLUE, ms=7, mec="white", mew=1, label="least of 66 sampled couplings")
    b.plot(n, w["proved_threshold_per_turn"] / 1e3 * n, "_", color=INK, ms=11, mew=2.2, label="proved lower bound")
    for e, lab in ((3, "3 TeV e⁺e⁻"), (13.6, "LHC"), (100, "100 TeV pp")):
        b.axhline(e, color=ORANGE, lw=1.5)
        b.text(12.5, e * 1.08, lab, ha="right", fontsize=8)
    b.set(yscale="log", ylim=(1.5, 300), xlim=(.4, 12.6), xlabel="winding number n", ylabel="least energy for a ring pair (TeV)", title="Where ring pairs start, cutoff ≥ 4m")
    b.set_yticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
    b.legend(loc="upper left", fontsize=8)
    save(fig, out, "production")


def floor(out):
    rows = [x for f in sorted((A / "theory").glob("region_*.json")) for x in json.loads(f.read_text())]
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
    s = np.geomspace(.08, 12, 200)
    a.plot(s, per_turn(s), color=INK, lw=2, label="proved floor")
    good, bad = [r for r in rows if r["B"] > 0], [r for r in rows if r["B"] < 0]
    a.plot([r["s"] for r in good], [r["K0"] for r in good], "o", color=BLUE, ms=5, mec="white", mew=.8, label="rings (66 couplings)")
    a.plot([r["s"] for r in bad], [r["K0"] for r in bad], "o", color="white", ms=5, mec=BLUE, mew=1.2, label="large rings buckle (5)")
    a.set(xscale="log", xlabel="s, strength of the four-derivative term", ylabel="energy per turn (F/g)", title="Every ring lies above the floor", ylim=(0, 320))
    a.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    a.legend(loc="upper left")
    b.plot([r["mass_over_quantum"] for r in good], [r["pair_over_cutoff"] for r in good], "o", color=BLUE, ms=5, mec="white", mew=.8)
    b.plot([r["mass_over_quantum"] for r in bad], [r["pair_over_cutoff"] for r in bad], "o", color="white", ms=5, mec=BLUE, mew=1.2)
    b.axhline(1, color=ORANGE, lw=1.5)
    b.text(1000, 1.08, "proved lower bound", ha="right", fontsize=8)
    b.axvline(3.5, color=INK, lw=1, ls=(0, (4, 3)))
    b.text(3.8, 60, "3.55, least of the sample", fontsize=8)
    b.set(xscale="log", yscale="log", xlim=(2.5, 1100), ylim=(.8, 100), xlabel="ring mass / (n × quantum mass)", ylabel="pair threshold / (n × validity limit)", title="Ring pairs start beyond the action's reach")
    b.set_xticks([3, 10, 30, 100, 300, 1000], ["3", "10", "30", "100", "300", "1000"])
    b.set_yticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
    save(fig, out, "floor")


def charged(out):
    r = load("verdicts/refined.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
    x = np.array([1 / 100, 1 / 196, 1 / 400])
    for k, col in (("2+", BLUE), ("2-", ORANGE), ("3-", AQUA), ("3+", INK)):
        v = r["G1b"][f"x=1 {k}"]
        a.plot(x, v["ratio"], "o", color=col, ms=6, mec="white", mew=1, label=k.replace("+", "⁺").replace("-", "⁻"))
        p = np.polyfit(x, v["ratio"], 1)
        a.plot([0, .0105], np.polyval(p, [0, .0105]), color=col, lw=1.5)
    a.axhline(1, color=SOFT, lw=1, ls=(0, (4, 3)))
    a.set(xlabel="1/n²", ylabel="shift of ω², solver / formula", title="Effect of the charge, x = 1", xlim=(0, .0108))
    a.legend(ncol=2)
    for name, col, lab in (("r+", BLUE, "3⁺ relation"), ("r-", ORANGE, "3⁻ relation")):
        for X, mk in ((0, "o"), (1, "s"), (3, "^")):
            v = r["G2"][f"x={X} {name}"]
            b.plot(x, np.array(v["values"]) * 100, mk, color=col, ms=6, mec="white", mew=1, label=f"{lab}, x = {X}")
    if "holdout" in r:
        for k, mk in (("r+ x=0", "o"), ("r- x=0", "o"), ("r+", "D"), ("r-", "D")):
            b.plot(1 / 289, r["holdout"][k]["found"] * 100, mk, color="white", ms=6, mec=BLUE if k[1] == "+" else ORANGE, mew=1.5, label={"r+ x=0": "open: holdout, 17 turns, x = 0", "r+": "open: holdout, 17 turns, x = 2"}.get(k))
    b.axhline(0, color=SOFT, lw=1, ls=(0, (4, 3)))
    b.set(xlabel="1/n²", ylabel="misfit of the relation (%)", title="Coupling-free relations, solved rings", xlim=(0, .0108))
    b.legend(fontsize=7.5)
    save(fig, out, "charged")


def stability(out):
    r = load("verdicts/stability.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
    G = [(int(n), v) for n, v in r["refined"]["G7"].items()]             # both on the mesh 0.2: absolute energies move with the mesh, differences much less
    one = [w["lump"] for w in G[0][1]["compact"] if w["h"] == .2]
    ring = one + [v["ring"]["0.2"] / n for n, v in G[1:]]
    a.plot([n for n, _ in G], ring, "-o", color=BLUE, ms=6, mec="white", mew=1, lw=1.8, label="ring")
    q = [(n, w) for n, v in G if n > 2 for w in v["compact"] if w["h"] == .2]
    a.plot([n for n, w in q], [w["lump"] / n for n, w in q], "s", color=ORANGE, ms=7, mec="white", mew=1, label="other state, from a compact start")
    a.set(xlabel="turns n", ylabel="energy per turn (F/g), mesh 0.2", title="Splitting costs energy, other shapes too")
    a.legend()
    for k, col, lab in (("kick10", ORANGE, "10% of the rest energy"), ("kick03", AQUA, "3%"), ("kick01", BLUE, "1%")):
        fine = f"stability/{k}_h.2.json"
        if (A / f"stability/{k}.json").exists():
            v = load(fine if (A / fine).exists() else f"stability/{k}.json")
            b.plot([m["t"] for m in v["log"]], [m["radius"] / v["log"][0]["radius"] for m in v["log"]], color=col, lw=1.6, label=lab)
    b.set(xlabel="time (1/gF)", ylabel="mean radius / start", title="Six-turn ring after a random kick")
    b.legend()
    save(fig, out, "stability")


def boundary(out):
    """Where rings buckle: bending stiffness of the line, and the softest levels of solved rings."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.5))
    d = load("theory/stiffness_boundary.json")
    a.fill_between([v["m2"] for v in d], [v["s0"] for v in d], .3, color="#e8f1fb", lw=0)
    a.plot([v["m2"] for v in d], [v["s0"] for v in d], "-o", color=BLUE, lw=1.8, ms=6, mec="white", mew=1)
    a.text(.0013, .255, "large rings stiff (B > 0)", fontsize=8)
    a.text(.0013, .155, "large rings buckle (B < 0)", fontsize=8)
    a.set(xscale="log", ylim=(.14, .27), xlabel="m₂, mass term", ylabel="s where the bending stiffness vanishes", title="Boundary for large rings")
    for d in load("boundary/summary.json"):
        if d["m2"] != .1:
            continue
        col, mk = {4: (INK, "D"), 6: (ORANGE, "s"), 10: (BLUE, "o"), 20: (AQUA, "^")}[d["n"]]
        a_p = {"2+": 7.2, "2-": 12., "3+": 72., "3-": 57.6, "4-": 240., "4+": 3600 / 17}
        r = [v for v in d["rows"] if v["s"] >= .19]
        unit = [next(q["thin"]["2+"] for f in ("", "fine_") if (A / f"boundary/{f}n{d['n']}_m.1.json").exists() for q in load(f"boundary/{f}n{d['n']}_m.1.json")["rows"] if q["s"] == v["s"]) / 7.2 / v["B"] for v in r]
        y = [min(v["levels"][k][0] / (a_p[k] * u) for k in a_p) for v, u in zip(r, unit)]
        b.plot([v["s"] for v in r], y, "-" + mk, color=col, lw=1.6, ms=6, mec="white", mew=1, label=f"{d['n']} turns")
    s = [.2, .25, .3, .4]
    q = {(v["s"], v["m2"], v["mesh"], v["box"]): v["B"] for v in load("theory/stiffness.json")}
    b.plot(s, [q[.2, .1, 200, 12.], q[.25, .1, 200, 12.], .597, 1.117], color=INK, lw=1.2, ls=(0, (4, 3)), label="infinite ring")
    b.axhline(0, color=SOFT, lw=1)
    b.set(xlabel="s (m₂ = 0.1)", ylabel="softest level, as a bending stiffness", title="Solved rings, m₂ = 0.1: below zero they buckle")
    b.legend()
    save(fig, out, "boundary")


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for f in sys.argv[2:] or ("production", "floor", "charged", "stability", "boundary"):
        globals()[f](out)
