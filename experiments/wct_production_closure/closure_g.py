"""Scores the charged-ring runs against Protocol G (G1 to G4). Reads audit/.../charged/*.json, writes the verdicts. Never edits the frozen registry."""
import glob
import json
import sys
from pathlib import Path

import numpy as np


def load(folder, s=1., m2=.1, h=.2):
    r = {}
    for f in sorted(glob.glob(str(Path(folder) / "*.json"))):
        d = json.load(open(f))
        if (d["s"], d["m2"], d["h"], d["pad"], d["far"]) == (s, m2, h, 5., 6.) and "_low" not in f:
            r[d["n"], d["x"]] = d
    return r


def om(d):
    return {w["level"]: w["omega2"][0] for w in d["rows"]}


def fit(ns, y, order=1):
    """value at n = infinity from a polynomial in 1/n^2; with three windings and order 1 the scatter is returned too."""
    a = np.vander(1 / np.array(ns, float) ** 2, order + 1, increasing=True)
    c, *_ = np.linalg.lstsq(a, np.array(y), rcond=None)
    return float(c[0]), float(np.abs(a @ c - y).max())


def main(folder, registry, out):
    reg = json.load(open(registry))["numerical"]
    r = load(folder)
    ns = sorted({n for n, _ in r})
    res = {"G1": {}, "G2": {}, "windings": ns}
    for x in (1., 3.):
        for lev, pred in reg["G1"]["predicted"][str(x)].items():
            meas = []
            for n in ns:
                a, b = om(r[n, x]), om(r[n, 0.])
                meas.append(.5 * (np.log(a[lev] / a["2+"]) - np.log(b[lev] / b["2+"])))
            q = [m / pred for m in meas]
            one, scatter = fit(ns, q)
            two = fit(ns, q, 2)[0] if len(ns) > 2 else None
            res["G1"][f"x={x:g} {lev}"] = dict(predicted=pred, measured=meas, ratio=q, extrapolated=one, scatter=scatter, quadratic=two, passed=bool(abs(one - 1) < .05))
    for x in (0., 1., 3.):
        rows = {"r+": [], "r-": []}
        for n in ns:
            a = om(r[n, x])
            rows["r+"].append(1 - (13.2 * a["2-"] - 12 * a["2+"]) / a["3+"])
            rows["r-"].append(1 - (9.6 * a["2-"] - 8 * a["2+"]) / a["3-"])
        res["G2"][f"x={x:g}"] = {k: dict(values=v, extrapolated=fit(ns, v)[0], quadratic=fit(ns, v, 2)[0] if len(ns) > 2 else None, passed=bool(abs(fit(ns, v)[0]) < .02)) for k, v in rows.items()}
    if 14 in ns:
        i = ns.index(14)
        for x in (1., 3.):
            for k in ("r+", "r-"):
                d = res["G2"][f"x={x:g}"][k]["values"][i] - res["G2"]["x=0"][k]["values"][i]
                res["G2"][f"x={x:g}"][k].update(change_at_14=d, change_passed=bool(abs(d) < .02))
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    return res


if __name__ == "__main__":
    r = main(*sys.argv[1:4])
    for k, v in r["G1"].items():
        print(k, ["%.3f" % q for q in v["ratio"]], "-> %.3f" % v["extrapolated"], v["quadratic"], v["passed"])
    for k, v in r["G2"].items():
        print(k, {a: (["%.4f" % q for q in b["values"]], "-> %.4f" % b["extrapolated"], b["quadratic"], b["passed"], b.get("change_at_14")) for a, b in v.items()})
