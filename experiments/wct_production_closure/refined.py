"""Refined score (Amendment 4): the runs already made, without the mesh h = 0.2, and predictions for one ring that had not been run.

Retrospective for n = 10, 14, 20: the rule was chosen after those runs were seen. Prospective only for the holdout ring.
python refined.py predict out.json            finite-size coefficients from the existing runs and the numbers predicted for n = 17, x = 2
python refined.py score out.json              refined score of G1, G1b, G2; score of the holdout if its runs exist
"""
import json
import sys
from pathlib import Path

import numpy as np

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"
LEVELS = ("2-", "2+", "3-", "3+")
RULES = {"r+": ("3+", 13.2, 12.), "r-": ("3-", 9.6, 8.)}
NS, XS = (10, 14, 20), (0., 1., 3.)


def level(n, x, m2=.1):
    """omega^2 per level at h -> 0: straight line in h^2 through h <= 0.16 (three meshes without charge, two with), and its error."""
    hs = (.16, .125, .1) if x == 0 else (.16, .125)
    d = [json.load(open(A / f"charged_scan/s1_m{str(m2).lstrip('0')}_n{n}_x{x:g}_h{str(h).lstrip('0')}_far6.json")) for h in hs]
    out = {}
    for i, w in enumerate(d[0]["rows"]):
        y, z = [q["rows"][i]["omega2"] for q in d], np.array(hs) ** 2
        a = float(np.polyfit(z, y, 1)[1])
        b = float(np.polyfit(z[-2:], y[-2:], 1)[1])
        out[w["level"]] = dict(omega2=a, error=abs(a - b) if len(hs) > 2 else None, shift=w["shift_thin"], thin=w["thin"])
    return out


def numbers(n, x, zero, at):
    r = {}
    if x:
        for k in LEVELS:
            r["shift " + k] = (at[k]["omega2"] - zero[k]["omega2"]) / at[k]["shift"]
    for name, (k, a, b) in RULES.items():
        r[name] = 1 - (a * at["2-"]["omega2"] - b * at["2+"]["omega2"]) / at[k]["omega2"]
    return r


def table():
    t = {}
    for n in NS:
        zero = level(n, 0.)
        for x in XS:
            t[n, x] = numbers(n, x, zero, zero if x == 0 else level(n, x))
    return t


def fit(t, key, x):
    """value(n) = v0 + v1/n^2, least squares over n = 10, 14, 20."""
    b, a = np.polyfit([1 / n ** 2 for n in NS], [t[n, x][key] for n in NS], 1)
    return float(a), float(b)


def predict(n=17, x=2.):
    t = table()
    out = {}
    for key in t[10, 1.]:
        lo, hi = (sum(c * k for c, k in zip(fit(t, key, y), (1, 1 / n ** 2))) for y in (1., 3.))
        out[key] = float(lo + (hi - lo) * (x - 1) / 2)
    for key in ("r+", "r-"):
        a, b = fit(t, key, 0.)
        out[key + " x=0"] = a + b / n ** 2
    return out


def score():
    t = table()
    reg = json.load(open(A / "registry_g.json"))["numerical"]["G1"]["predicted"]
    r = dict(status="retrospective: the rule was chosen after these runs had been seen", table={f"n={n} x={x:g}": v for (n, x), v in t.items()}, G1={}, G1b={}, G2={})
    lev = {(n, x): level(n, x) for n in NS for x in XS}
    ln = lambda n, x, k: .5 * np.log(lev[n, x][k]["omega2"] / lev[n, x]["2+"]["omega2"])
    for x in (1., 3.):
        for k, pred in reg[str(x)].items():
            q = [float((ln(n, x, k) - ln(n, 0., k)) / pred) for n in NS]
            a = float(np.polyfit([1 / n ** 2 for n in NS], q, 1)[1])
            r["G1"][f"x={x:g} {k}"] = dict(ratio=q, extrapolated=a, passed=bool(abs(a - 1) < .05))
        for k in LEVELS:
            q = [t[n, x]["shift " + k] for n in NS]
            a = fit(t, "shift " + k, x)[0]
            r["G1b"][f"x={x:g} {k}"] = dict(ratio=q, extrapolated=a, passed=bool(abs(a - 1) < .05))
    for x in XS:
        for name in RULES:
            a, b = fit(t, name, x)
            r["G2"][f"x={x:g} {name}"] = dict(values=[t[n, x][name] for n in NS], extrapolated=a, slope=b, passed=bool(abs(a) < .02))
    f = A / "theory/holdout_prediction.json"
    if f.exists() and (A / "charged_scan/s1_m.1_n17_x2_h.125_far6.json").exists():
        p = json.load(open(f))["predicted"]
        zero = level(17, 0.)
        got = {**numbers(17, 2., zero, level(17, 2.)), **{k + " x=0": v for k, v in numbers(17, 0., zero, zero).items()}}
        r["holdout"] = {k: dict(predicted=p[k], found=got[k], difference=got[k] - p[k], passed=bool(abs(got[k] - p[k]) < (.01 if k.startswith("shift") else .005))) for k in p}
    return r


if __name__ == "__main__":
    what, out = sys.argv[1:3]
    r = dict(n=17, x=2., rule="shift within 0.01, relations within 0.005", predicted=predict()) if what == "predict" else score()
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    if what == "predict":
        print(json.dumps(r, indent=1))
    else:
        for g in ("G1", "G1b", "G2"):
            for k, v in r[g].items():
                print(g, k, ["%.4f" % q for q in v.get("ratio", v.get("values"))], "-> %.4f" % v["extrapolated"], v["passed"])
        for k, v in r.get("holdout", {}).items():
            print("holdout", k, "predicted %.4f found %.4f" % (v["predicted"], v["found"]), v["passed"])
