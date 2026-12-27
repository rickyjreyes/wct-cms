"""Post-hoc diagnostics, written AFTER the Protocol B result.  They explain it and change no verdict.
python posthoc.py PAPER.txt"""
from __future__ import annotations

import json
import sys

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.stats import chi2

import constrained
from constrained import RANGE, XSEC, Fit, drell_yan, load, wave
from prospective import K_GEO, constrained as p2
from spectra import OMEGA, PHASE
from study import AUDIT, DEV, templates
from unfolded import table3

LABELS = [f"{p}{i:02d}" for p in "HG" for i in range(6)]


def new_data():
    D = [load(AUDIT / f"prospective/pairpt/{l}.npz") for l in LABELS]
    return sum(d["20_10_iso_os"] for d in D).sum(1).astype(float), sum(d["20_10_anti_os"] for d in D).sum(1).astype(float), D


def cross_section_ratio():
    """P2 with the ratio of the two simulated samples changed (the inputs 18610 and 6077.22 pb were not verified against a source)"""
    n, hf, _ = new_data()
    out, keep = {}, dict(constrained.XSEC)
    for f in (0.8, 0.9, 1.0, 1.1, 1.2):
        constrained.XSEC["dy10"] = keep["dy10"] * f
        dy = templates()[1]
        out[str(f)] = {k: dict(chi2=v["chi2"], ndf=v["ndf"], amplitude=v["amplitude"], z_exclusion=v["z_exclusion"]) for k, v in p2(n, dy, hf).items()}
    constrained.XSEC.update(keep)
    return out


def thresholds():
    """P2 on the new files with pT > 25/15 GeV"""
    _, _, D = new_data()
    n, hf = (sum(d[f"25_15_{k}_os"] for d in D).sum(1).astype(float) for k in ("iso", "anti"))
    return {k: {a: v[a] for a in ("chi2", "ndf", "amplitude", "statistical")} for k, v in p2(n, templates("25_15")[1], hf).items()}


def frequency_scan():
    """chi2 gain of a free-phase wave of any frequency over the conventional model, new files, simulation d = 2"""
    n, hf, _ = new_data()
    f = Fit(n, templates()[1], hf, 2).run()
    k = np.arange(2, 20.01, 0.1)
    g = [f.linear(wave(v, 0.0)) for v in k]
    return dict(k=k.round(2).tolist(), gain=[float(v[2]) for v in g], amplitude=[float(np.hypot(*v[0])) for v in g], best_k=float(k[int(np.argmax([v[2] for v in g]))]))


def dressed(path):
    """P6 with radiation: template (1-f) Born + f (after radiation), f fitted, because the published mass uses leptons dressed within 0.1"""
    t, _ = table3(open(path, encoding="utf-8").read())
    lo, hi, v = t[:, 0], t[:, 1], t[:, 2]
    use = (lo >= 15) & (hi <= 120) & ((hi <= 80) | (lo >= 100))
    lo, hi, v, total = lo[use], hi[use], v[use], t[use, 6]
    rel = np.hypot(total / v, 0.1 / np.sqrt(12) / (v / 10 ** np.floor(np.log10(v) + 1e-9)))
    z = np.load(AUDIT / "histograms/radiation.npz")
    E = z["edges"]
    m = np.sqrt(E[1:] * E[:-1])

    def shape(kind, w=1.0):
        h = sum(z[f"{s}_{kind}"] * XSEC[s] / float(z["n" + s[2:]]) for s in ("dy10", "dy50"))
        C = np.r_[0, np.cumsum(h * w)]
        return (np.interp(np.log(hi), np.log(E), C) - np.interp(np.log(lo), np.log(E), C)) / (hi - lo)

    C2 = np.r_[0, np.cumsum(sum(z[f"{s}_lhe"] * (XSEC[s] / float(z["n" + s[2:]])) ** 2 for s in ("dy10", "dy50")))]
    et = np.sqrt(np.interp(np.log(hi), np.log(E), C2) - np.interp(np.log(lo), np.log(E), C2)) / (hi - lo) / shape("lhe")
    s = np.hypot(rel, et)
    x = np.log(np.sqrt(lo * hi))
    x = 2 * (x - x[0]) / (x[-1] - x[0]) - 1
    out = []
    for d in (1, 2, 3):
        best = None
        for f in np.linspace(0, 1, 101):
            T = (1 - f) * shape("lhe") + f * shape("bare")
            waves = [((1 - f) * shape("lhe", w) + f * shape("bare", w)) / T for w in (np.cos(OMEGA * np.log(m) - PHASE), np.sin(OMEGA * np.log(m) - PHASE))]
            y = np.log(v / T) / s
            for name, G in (("none", []), ("locked", waves[:1]), ("free", waves)):
                A = np.c_[chebvander(x, d), np.array(G).T.reshape(len(x), -1)] / s[:, None]
                b = np.linalg.lstsq(A, y, rcond=None)[0]
                c = float(np.sum((y - A @ b) ** 2))
                best = best or {}
                if name not in best or c < best[name][0]:
                    best[name] = (c, float(f), b[d + 1:].tolist(), np.sqrt(np.diag(np.linalg.inv(A.T @ A)))[d + 1:].tolist())
        ndf = len(x) - d - 2
        out.append(dict(degree=d, ndf=ndf, p=float(chi2.sf(best["none"][0], ndf)), **{k: dict(chi2=a, radiated_fraction=b, amplitudes=c, errors_at_fixed_fraction=e) for k, (a, b, c, e) in best.items()}))
    return out


if __name__ == "__main__":
    r = dict(cross_section_ratio=cross_section_ratio(), thresholds_25_15=thresholds(), frequency_scan=frequency_scan(), unfolded_with_radiation=dressed(sys.argv[1]))
    (AUDIT / "prospective/posthoc.json").write_text(json.dumps(r, indent=1) + "\n")
    for f, v in r["cross_section_ratio"].items():
        print("ratio", f, {k: (round(a["chi2"]), round(100 * a["amplitude"], 2), round(a["z_exclusion"], 1)) for k, a in v.items()})
    print("25/15", {k: (round(a["chi2"]), a["ndf"], round(100 * a["amplitude"], 2), round(100 * a["statistical"], 2)) for k, a in r["thresholds_25_15"].items()})
    s = r["frequency_scan"]; print("best k", s["best_k"], [(k, round(g), round(100 * a, 1)) for k, g, a in zip(s["k"], s["gain"], s["amplitude"])][::10])
    for a in r["unfolded_with_radiation"]:
        print(json.dumps(a))
