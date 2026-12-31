"""Scores the mesh-extrapolated runs of charged_scan.py: tests G1 to G4 with the frozen predictions and tolerances (amended runs) and G1b (Amendment 2).

Order of limits: h^2 -> 0 at fixed winding (straight line through h = 0.2, 0.16, 0.125; the spread between the fit and the line through the two finest meshes is
the error), then 1/n^2 -> 0 over n = 10, 14, 20 (straight line; the quadratic through the same points gives the error).
"""
import json
import sys
from pathlib import Path

import numpy as np


def load(folder):
    r = {}
    for f in sorted(Path(folder).glob("*.json")):
        d = json.load(open(f))
        sym = f.stem.endswith("_sym")
        r[(d["s"], d["m2"], d["n"], d["x"], d["h"], d["far"], sym)] = d
    return r


def limit(h, y):
    """h^2 -> 0 with an error."""
    h, y = np.array(h) ** 2, np.array(y)
    a = np.polyfit(h, y, 1)[1]
    b = a if len(h) < 3 else np.polyfit(np.sort(h)[:2], y[np.argsort(h)[:2]], 1)[1]
    return float(a), float(abs(a - b))


def table(r, m2, hs, ns, xs):
    out = {}
    for n in ns:
        for x in xs:
            runs = [r[(1., m2, n, x, h, 6., False)] for h in hs]
            out[n, x] = {}
            for i, w in enumerate(runs[0]["rows"]):
                v, e = limit(hs, [q["rows"][i]["omega2"] for q in runs])
                out[n, x][w["level"]] = dict(omega2=v, error=e, thin=w["thin"], shift=w["shift_thin"], share=min(q["rows"][i]["total_share"] for q in runs))
    return out


def far(ns, y):
    a = 1 / np.array(ns, float) ** 2
    lin = np.polyfit(a, y, 1)[1]
    quad = np.polyfit(a, y, 2)[2] if len(ns) > 2 else lin
    return float(lin), float(quad)


def main(folder, registry, out):
    reg = json.load(open(registry))["numerical"]
    r = load(folder)
    res = dict(levels={}, G1={}, G1b={}, G2={}, G3={}, G4={})
    ns, xs, hs = (10, 14, 20), (0., 1., 3.), (.2, .16, .125)
    t = table(r, .1, hs, ns, xs)
    res["levels"] = {f"n={n} x={x:g}": v for (n, x), v in t.items()}
    ln = lambda n, x, k: .5 * np.log(t[n, x][k]["omega2"] / t[n, x]["2+"]["omega2"])
    for x in (1., 3.):
        for k, pred in reg["G1"]["predicted"][str(x)].items():
            q = [(ln(n, x, k) - ln(n, 0., k)) / pred for n in ns]
            a, b = far(ns, q)
            res["G1"][f"x={x:g} {k}"] = dict(predicted=pred, ratio=q, extrapolated=a, quadratic=b, passed=bool(abs(a - 1) < .05))
        for k in ("2+", "2-", "3-", "3+"):
            q = [(t[n, x][k]["omega2"] - t[n, 0.][k]["omega2"]) / t[n, x][k]["shift"] for n in ns]
            a, b = far(ns, q)
            res["G1b"][f"x={x:g} {k}"] = dict(ratio=q, extrapolated=a, quadratic=b, passed=bool(abs(a - 1) < .05))
    rules = {"r+": ("3+", 13.2, 12.), "r-": ("3-", 9.6, 8.)}
    for x in xs:
        for name, (k, a, b) in rules.items():
            v = [1 - (a * t[n, x]["2-"]["omega2"] - b * t[n, x]["2+"]["omega2"]) / t[n, x][k]["omega2"] for n in ns]
            lin, quad = far(ns, v)
            res["G2"][f"x={x:g} {name}"] = dict(values=v, extrapolated=lin, quadratic=quad, passed=bool(abs(lin) < .02))
            if x:
                d = v[1] - res["G2"][f"x=0 {name}"]["values"][1]
                res["G2"][f"x={x:g} {name}"].update(change_at_14=d, change_passed=bool(abs(d) < .02))
    if (1., .1, 20, 0., .1, 6., False) in r:                          # Amendment 3: the uncharged rings once more, without the coarsest mesh
        u = table(r, .1, (.16, .125, .1), ns, (0.,))
        res["levels_fine"] = {f"n={n} x={x:g}": v for (n, x), v in u.items()}
        res["G2_amendment3"] = {}
        for name, (k, a, b) in rules.items():
            v = [1 - (a * u[n, 0.]["2-"]["omega2"] - b * u[n, 0.]["2+"]["omega2"]) / u[n, 0.][k]["omega2"] for n in ns]
            lin, quad = far(ns, v)
            res["G2_amendment3"][f"x=0 {name}"] = dict(values=v, extrapolated=lin, quadratic=quad, passed=bool(abs(lin) < .02))
    sym = [r[(1., .1, 10, 1., h, 6., True)] for h in hs]
    low = t[10, 1.]["2+"]["omega2"]
    for i, w in enumerate(sym[0]["rows"]):
        v = [q["rows"][i]["best"] for q in sym]
        lin, _ = limit(hs, v)
        res["G3"][w["level"]] = dict(values=v, extrapolated=lin, relative=lin / low, passed=bool(abs(lin) < .02 * low), leak=max(q["rows"][i]["leak"] for q in sym))
    u = table(r, 1., (.16, .125), (10, 14), (0., 1.))
    res["levels_m1"] = {f"n={n} x={x:g}": v for (n, x), v in u.items()}
    lm = lambda n, x, k: .5 * np.log(u[n, x][k]["omega2"] / u[n, x]["2+"]["omega2"])
    for k, pred in reg["G4"]["predicted"].items():
        q = [(lm(n, 1., k) - lm(n, 0., k)) / pred for n in (10, 14)]
        a, _ = far((10, 14), q)
        res["G4"][k] = dict(predicted=pred, ratio=q, extrapolated=a, passed=bool(abs(a - 1) < .1))
    box = {}
    for key in ((1., .1, 10, 1., .2, 9., False), (1., .1, 10, 3., .2, 4., False)):
        if key in r:
            a, b = r[key], r[(*key[:5], 6., False)]
            box[f"x={key[3]:g} box {key[5]:g}R against 6R"] = {w["level"]: w["omega2"] / v["omega2"] - 1 for w, v in zip(a["rows"], b["rows"])}
    res["box"] = box
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    return res


if __name__ == "__main__":
    r = main(*sys.argv[1:4])
    f = lambda v: ["%.4f" % q for q in v]
    for g in ("G1", "G1b", "G4"):
        for k, v in r[g].items():
            print(g, k, f(v["ratio"]), "-> %.3f" % v["extrapolated"], "quad", v.get("quadratic"), v["passed"])
    for k, v in [*r["G2"].items(), *r.get("G2_amendment3", {}).items()]:
        print("G2", k, f(v["values"]), "-> %.4f" % v["extrapolated"], "quad %.4f" % v["quadratic"], v["passed"], v.get("change_at_14"), v.get("change_passed"))
    for k, v in r["G3"].items():
        print("G3", k, v)
    print(r["box"])
