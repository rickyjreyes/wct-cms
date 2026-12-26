"""Figures of the report, PDF and PNG.  python figures.py PAPER.txt"""
from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from constrained import CENTERS, RANGE, XSEC, Fit, wave
from posthoc import new_data
from spectra import OMEGA, PHASE
from study import AUDIT, HISTORICAL, Linear, cheb, full, templates
from unfolded import table3

BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.edgecolor": "#b5b5b5", "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False, "lines.linewidth": 1.8, "pdf.fonttype": 42})
OUT = AUDIT / "figures"


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    for e in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{e}", dpi=220, bbox_inches="tight", metadata={"CreationDate": None} if e == "pdf" else None)
    plt.close(fig)


def logx(ax, ticks):
    ax.set_xscale("log"); ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks]); ax.minorticks_off()


def geometry():
    g = json.loads((AUDIT / "geometry/geometry.json").read_text())
    err = json.loads((AUDIT / "geometry/density_erratum.json").read_text())
    q = g["quarkonia"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=0.75))
    s = q["cornell"]["states"]
    x, y = [v["pdg"] for v in s.values()], [v["E0_current"] for v in s.values()]
    a.plot([0.8, 14], [0.8, 14], color=MUTED, lw=1, ls="--")
    a.text(4.4, 5.6, "energy = mass", color=MUTED, rotation=45, ha="center", va="center", fontsize=8)
    a.plot(x, y, "o", color=BLUE, ms=7, mec="white", mew=1)
    for (n, v), (dx, dy, ha) in zip(s.items(), ((-6, 2, "right"), (7, -3, "left"), (0, 7, "center"), (7, -2, "left"), (4, -11, "left"))):
        a.annotate(n.replace("Upsilon", "Υ").replace("psi", "ψ"), (v["pdg"], v["E0_current"]), (dx, dy), textcoords="offset points", fontsize=8, ha=ha)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(1.7, 20); a.set_ylim(0.8, 14)
    for ax, t in ((a.xaxis, (2, 3, 5, 10, 20)), (a.yaxis, (1, 2, 3, 5, 10))):
        ax.set_ticks(t); ax.set_ticklabels(map(str, t)); ax.set_minor_locator(matplotlib.ticker.NullLocator())
    a.set_xlabel("measured mass (GeV)"); a.set_ylabel("ħc√λ from the geometry (GeV)"); a.set_title("a  Rest energies")
    k0 = g["target"]["k0"]
    rows = [("J/ψ–Υ(1S), Cornell (primary)", q["cornell"]["current"]["k_primary"], True), ("same, all five states", q["cornell"]["current"]["k_collective"], False), ("same, charge density", err["cornell"]["k_primary"], False),
            ("J/ψ–Υ(1S), Martin", q["martin"]["current"]["k_primary"], False), ("J/ψ–Υ(1S), logarithmic", q["logarithmic"]["current"]["k_primary"], False), ("J/ψ–Υ(1S), measured masses", q["measured_masses"]["k_primary"], False),
            ("circle, unpolarized", g["loops"]["circle"]["unpolarized"]["k_first_pair"], False), ("circle, transverse", g["loops"]["circle"]["transverse"]["k_first_pair"], False), ("circle, longitudinal", g["loops"]["circle"]["longitudinal"]["k_first_pair"], False)]
    b.axvspan(k0 * np.exp(-0.05), k0 * np.exp(0.05), color="#d9d9d9", lw=0)
    for i, (n, k, p) in enumerate(rows):
        b.plot(k, i, "o", ms=8, color=BLUE if p else "white", mec=BLUE, mew=1.5); b.text(k + 0.6, i, f"{k:.2f}", va="center", fontsize=8)
    b.set_yticks(range(len(rows))); b.set_yticklabels([r[0] for r in rows], color=INK); b.invert_yaxis(); b.set_xlim(4, 21); b.set_xlabel("frequency k in ln(m)")
    b.text(k0, -0.85, "CMS 7.03 ± 5%", ha="center", fontsize=8, color=MUTED); b.set_ylim(8.6, -0.6); b.set_title("b  Frequencies", pad=16)
    save(fig, "fig1_geometry")


def identifiability():
    n0, dy, hf0, _ = templates()
    n, hf, _ = new_data()
    f = Fit(n, dy, hf, 2).run()
    m, x = CENTERS[RANGE], np.log(CENTERS[RANGE])
    model = full(f)
    fig, ax = plt.subplots(3, 1, figsize=(6.8, 7.2), sharex=True, gridspec_kw=dict(hspace=0.32))
    lo = m < 90

    def seg(a, y, **k):
        a.plot(m[lo], y[lo], **k); k.pop("label", None); a.plot(m[~lo], y[~lo], **k)

    def binned(y, e, size=5):
        out = []
        for part in (np.flatnonzero(lo), np.flatnonzero(~lo)):
            for i in range(0, len(part) - size + 1, size):
                j = part[i:i + size]; w = 1 / e[j] ** 2
                out.append((np.exp(x[j].mean()), (w * y[j]).sum() / w.sum(), w.sum() ** -0.5))
        return np.array(out).T

    y = n[RANGE]
    for a, (title, mean) in zip(ax, (("a  Isolated pairs after a degree-7 polynomial: a wave-like residual", None), ("b  Model with no wave in it, same procedure: the same residual", None), ("c  Isolated pairs after the background from simulation and control data", None))):
        a.axhline(0, color="#b5b5b5", lw=0.8); a.set_title(title); a.axvspan(80, 100, color="#efefef", lw=0); a.grid(axis="y", color=GRID, lw=0.6); a.set_axisbelow(True)
    p = Linear(n, cheb(7)); q = Linear(model, cheb(7))
    err = 1 / np.sqrt(p.mu)
    M, Y, E = binned(y / p.mu - 1, err); ax[0].errorbar(M, 100 * Y, 100 * E, fmt="o", ms=4, color=BLUE, lw=1)
    seg(ax[1], 100 * (model[RANGE] / q.mu - 1), color=ORANGE)
    mu, v = f.parts(f.p)
    M, Y, E = binned(y / mu - 1, np.sqrt(mu + v) / mu); ax[2].errorbar(M, 100 * Y, 100 * E, fmt="o", ms=4, color=BLUE, lw=1, label="data")
    seg(ax[2], 100 * HISTORICAL * wave()[0][RANGE], color=AQUA, label="wave of the historical size, 12.3%")
    ax[2].legend(loc="upper left", ncol=2, fontsize=8)
    for a, l in zip(ax, ((-50, 60), (-50, 60), (-24, 32))):
        a.set_ylim(*l); a.set_ylabel("residual (%)")
    ax[1].text(89.5, -43, "Z, not used", ha="center", fontsize=7.5, color=MUTED)
    logx(ax[2], (12, 15, 20, 30, 40, 60, 80, 100, 120)); ax[2].set_xlim(11.8, 121); ax[2].set_xlabel("dimuon mass (GeV)")
    save(fig, "fig2_identifiability")


def recurrence():
    r = json.loads((AUDIT / "prospective/result.json").read_text())
    h = json.loads((AUDIT / "history/history.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.4), gridspec_kw=dict(wspace=0.35))
    F = r["P1"]["files"]
    old = {l: next(v for v in h["first_100k"][l] if v["degree"] == 7)["locked_amplitude"] for l in ("H1", "H2", "G1", "G2")}
    for i, (l, v) in enumerate(old.items()):
        a.errorbar(v, i, xerr=0.086, fmt="o", ms=6, color=ORANGE, lw=1.3, label="opened before" if i == 0 else None)
    for i, (l, v) in enumerate(F.items()):
        a.errorbar(v["amplitude"], i + 4.6, xerr=v["amplitude"] / v["z"], fmt="o", ms=6, color=BLUE, lw=1.3, label="new, single evaluation" if i == 0 else None)
    a.set_yticks(list(range(4)) + [i + 4.6 for i in range(12)]); a.set_yticklabels(list(old) + list(F), fontsize=7.5); a.invert_yaxis(); a.axvline(0, color="#b5b5b5", lw=0.8); a.set_xlim(-0.05, 1.3); a.set_ylim(18.6, -0.8)
    a.set_xlabel("locked amplitude (Pearson units)"); a.legend(loc="lower left", fontsize=8, handletextpad=0.3, ncol=2, columnspacing=1, borderaxespad=0.1); a.set_title("a  The residual recurs (degree 7)")
    for l, c, mk in zip(("H1", "H2", "G1", "G2"), (BLUE, BLUE, ORANGE, ORANGE), "osos"):
        v = [w for w in h["first_100k"][l] if w["degree"] >= 5]
        b.plot([w["degree"] for w in v], [w["locked_amplitude"] for w in v], marker=mk, ms=5, color=c, mfc=c if mk == "o" else "white", label=l, lw=1.4)
    b.axhline(0, color="#b5b5b5", lw=0.8); b.set_xticks((5, 6, 7, 8, 9, 10, 12, 16)); b.set_xlabel("degree of the polynomial background"); b.set_ylabel("locked amplitude"); b.legend(fontsize=8); b.set_title("b  and vanishes with flexibility")
    save(fig, "fig3_recurrence")


def sensitivity():
    s = json.loads((AUDIT / "development/study.json").read_text())
    r = json.loads((AUDIT / "prospective/result.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.3), gridspec_kw=dict(wspace=0.95, width_ratios=[1, 1]))
    T = s["toys"]["simulation d=2"]
    a.plot([0, 14], [0, 14], color=MUTED, lw=1, ls="--")
    for k, c, n in (("simulation+HF, d=2", BLUE, "simulation-based"), ("polynomial, degree 7", ORANGE, "polynomial, degree 7")):
        a.errorbar([100 * t["injected"] for t in T[k]], [100 * t["mean"] for t in T[k]], [100 * t["spread"] for t in T[k]], fmt="o-", ms=6, color=c, lw=1.4, label=n)
    a.text(8.6, 4.6, "correct", color=MUTED, fontsize=8); a.set_xlabel("injected wave (%)"); a.set_ylabel("recovered wave (%)"); a.set_ylim(-3, 52); a.legend(fontsize=8, loc="center left", bbox_to_anchor=(0, 0.5)); a.set_title("a  Injection and recovery")
    F = s["20_10"]
    names = [(f"simulation+HF, d={d}", f"simulation-based, d={d}") for d in (1, 2, 3, 4)] + [(f"polynomial, degree {d}", f"polynomial, degree {d}") for d in (5, 7, 9, 12)] + [(f"spline, {k} intervals", f"spline, {k} intervals") for k in (4, 8, 16)]
    for i, (k, n) in enumerate(names):
        v, ok = 100 * F[k]["retention"], F[k]["chi2"] / F[k]["ndf"] < 1.3
        b.barh(i, v, height=0.62, color=BLUE if ok else "#c9c9c9"); b.text(v + 1.5, i, f"{v:.0f}%" if v >= 1 else "<1%", va="center", fontsize=8)
    b.set_yticks(range(len(names))); b.set_yticklabels([n for _, n in names], color=INK); b.invert_yaxis(); b.set_xlim(0, 100)
    b.set_xlabel("sensitivity kept (%)"); b.set_title("b  Sensitivity to the wave")
    b.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color="#c9c9c9")], labels=["describes the data", "χ²/ndf > 1.3"], fontsize=8, loc="upper center", bbox_to_anchor=(0.4, -0.18), ncol=2)
    save(fig, "fig4_sensitivity")


def unfolded(path):
    t, _ = table3(open(path, encoding="utf-8").read())
    t = t[(t[:, 0] >= 15) & (t[:, 1] <= 120)]
    z = np.load(AUDIT / "histograms/radiation.npz"); E = z["edges"]
    P = json.loads((AUDIT / "prospective/posthoc.json").read_text())["unfolded_with_radiation"][0]
    def shape(kind):
        h = sum(z[f"{s}_{kind}"] * XSEC[s] / float(z["n" + s[2:]]) for s in ("dy10", "dy50"))
        C = np.r_[0, np.cumsum(h)]
        return (np.interp(np.log(t[:, 1]), np.log(E), C) - np.interp(np.log(t[:, 0]), np.log(E), C)) / (t[:, 1] - t[:, 0])
    f = P["none"]["radiated_fraction"]
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    m = np.sqrt(t[:, 0] * t[:, 1]); fit = (m < 80) | (m > 101)
    x = np.log(m)
    for T, c, l in ((shape("lhe"), ORANGE, "template without radiation (frozen)"), ((1 - f) * shape("lhe") + f * shape("bare"), BLUE, "template with radiation (post hoc)")):
        r = t[:, 2] / T
        c1 = np.polyfit(x[fit], np.log(r[fit]), 1, w=(t[:, 2] / t[:, 6])[fit])
        ax.errorbar(m, 100 * (r / np.exp(np.polyval(c1, x)) - 1), 100 * t[:, 6] / t[:, 2], fmt="o", ms=5, color=c, lw=1.1, label=l)
    g = np.geomspace(15, 120, 300); ax.plot(g, 100 * HISTORICAL * np.cos(OMEGA * np.log(g) - PHASE), color=AQUA, lw=1.5, label="wave of the historical size")
    ax.axhline(0, color="#b5b5b5", lw=0.8); ax.axvspan(80, 100, color="#efefef", lw=0, zorder=0); logx(ax, (15, 20, 30, 40, 60, 80, 100, 120)); ax.set_ylim(-45, 85)
    ax.set_xlabel("dimuon mass (GeV)"); ax.set_ylabel("published dσ/dm vs template (%)"); ax.legend(fontsize=8, loc="upper left"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    save(fig, "fig5_unfolded")


if __name__ == "__main__":
    geometry(); identifiability(); recurrence(); sensitivity(); unfolded(sys.argv[1])
