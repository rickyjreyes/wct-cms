"""Level ratios of finite rings in the healthy theory: h -> 0 extrapolation of healthy_modes.py, the 1/n^2 correction, and what it does to the relation test.

ln(E_j/E(2+)) = ln(thin ring) + C_j / n^2. Frozen Protocol F used the thin-ring numbers with fixed errors; see reports/PROTOCOL_F_AMENDMENT_1.md.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import chi2, norm

LEVELS = {"2+": (2, 1), "2-": (2, -1), "3-": (3, 1), "3+": (3, -1)}
THIN = np.log([np.sqrt(5 / 3), np.sqrt(8), np.sqrt(10)])
C = np.array([-.45, -2.4, -3.0])                                      # amended central values and errors of C_j
DC = np.array([.2, .5, .5])
SPAN = np.log(10.)


def extrapolate(folder):
    runs = {}
    for f in glob.glob(os.path.join(folder, "healthy_modes_*.json")):
        r = json.load(open(f))
        runs.setdefault((r["s"], r["m2"], r["n"]), []).append(r)
    rows = []
    for (s, m2, n), v in sorted(runs.items()):
        v.sort(key=lambda r: r["h"])
        h2 = np.array([r["h"] ** 2 for r in v])

        def limit(c):
            y = [next(x for x in r["rows"] if (x["p"], x["par"]) == c)["omega2"][0] for r in v]
            return float(np.polyval(np.polyfit(h2, y, 1), 0))
        thin = {k: next(x for x in v[0]["rows"] if (x["p"], x["par"]) == c)["thin"] for k, c in LEVELS.items()}
        w = {k: limit(c) for k, c in LEVELS.items()}
        zero = [limit(c) for c in ((0, -1), (1, 1), (1, -1))]
        slip = max(abs(z) for z in zero)
        low = min(min(x["omega2"]) for x in v[0]["rows"])
        rows.append(dict(s=s, m2=m2, n=n, h=[r["h"] for r in v], R=v[0]["R_thin"], omega2=w, to_thin={k: w[k] / thin[k] for k in w}, zero_modes=zero, lowest_on_finest_grid=low,
                         ratios={k: float(np.sqrt(w[k] / w["2+"])) for k in ("2-", "3-", "3+")},
                         C=[float(.5 * np.log(w[k] / thin[k] / (w["2+"] / thin["2+"])) * n * n) for k in ("2-", "3-", "3+")], C_error=float(.5 * slip / w["2+"] * n * n * 2 ** .5)))
    return rows


def relation(sd, known_n=None, nmin=10, count=400000, seed=0):
    """Chance that three unrelated levels, log-uniform over a factor of ten above the first, fit the law as well as a typical true ring (median chi^2)."""
    x = np.linspace(0, 1 / nmin ** 2, 41) if known_n is None else np.array([1 / known_n ** 2])
    c = THIN + np.outer(x, C)
    var = np.asarray(sd) ** 2 + np.outer(x, DC) ** 2 + (5 * x[:, None] ** 2) ** 2
    T = chi2.median(3 if known_n else 2)
    lo, hi = (c - 6 * var ** .5).min(0), (c + 6 * var ** .5).max(0)
    u = np.random.default_rng(seed).uniform(lo, hi, (count, 3))
    best = np.full(count, np.inf)
    for i in range(len(x)):
        best = np.minimum(best, ((u - c[i]) ** 2 / var[i]).sum(1))
    p = 6 * np.prod(hi - lo) / SPAN ** 3 * np.mean(best < T)          # six orderings
    return float(p), float(norm.isf(p))


def main(folder, boxes, out):
    rows = extrapolate(folder)
    r = dict(C=C.tolist(), C_error=DC.tolist(), rows=rows, relation=[])
    for e in json.load(open(boxes))["errors"]:
        if e["B"] == 100. and e["photons_per_level"] >= 100:
            a, b = relation(e["sd_log_ratios"]), relation(e["sd_log_ratios"], 10)
            r["relation"].append(dict(eta=e["eta"], photons_per_level=e["photons_per_level"], frozen_z=e["relation_z"], n_unknown_z=a[1], n_10_known_z=b[1]))
    r["best"] = dict(n_unknown_z=relation([1e-4] * 3)[1], n_10_known_z=relation([1e-4] * 3, 10)[1])
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:4])
    for x in r["rows"]:
        print(x["s"], x["m2"], x["n"], x["h"], {k: round(v, 4) for k, v in x["ratios"].items()}, "C", [round(c, 2) for c in x["C"]], "+-", round(x["C_error"], 2), "zero", ["%.0e" % z for z in x["zero_modes"]])
    for x in r["relation"]:
        print({k: round(v, 3) for k, v in x.items()})
    print(r["best"])
