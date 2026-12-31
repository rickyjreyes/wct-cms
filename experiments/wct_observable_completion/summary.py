"""Pool the toy runs of ring_statistics.py and photon_boxes.py into one summary."""
import glob
import json
import sys

import numpy as np
from scipy.stats import norm


def null(folder):
    T = [json.load(open(f)) for f in sorted(glob.glob(folder + "/tail_*.json"))]
    d = np.concatenate([t["direct"] for t in T])
    w = np.array([r for t in T for r in t["weighted"]])
    rows = []
    for q in (4., 9., 16., 25., 36.):
        r = dict(q=q, z_local=q ** .5, direct=int((d >= q).sum()), direct_toys=len(d))
        for z in (4., 5.5):
            x = w[w[:, 0] == z]
            y = x[:, 2] * (x[:, 1] >= q)
            r[f"p_{z}"], r[f"error_{z}"] = float(y.mean()), float(y.std() / len(y) ** .5)
        a, b = (1 / max(r[f"error_{z}"], 1e-300) ** 2 if r[f"p_{z}"] > 0 else 0 for z in (4., 5.5))
        best = "4.0" if q <= 16 else "5.5"                            # proposal centred nearer to the threshold
        r["p"], r["z_global"] = r["p_" + best], float(norm.isf(r["p_" + best]))
        rows.append(r)
    return dict(zero_fraction=float((d < 1e-6).mean()), rows=rows)


def coverage(folder):
    R = [json.load(open(f)) for f in sorted(glob.glob(folder + "/coverage_*.json"))]
    out = []
    for i in range(len(R[0])):
        c = [r[i] for r in R]
        n = sum(x["toys"] for x in c)
        b = np.concatenate([x["best"] for x in c]) / c[0]["E"]
        t = np.concatenate([x["total"] for x in c]) / sum(c[0]["yields"])
        out.append(dict(lumi=c[0]["lumi"], E=c[0]["E"], pairs=sum(c[0]["yields"]), toys=n, in68=sum(x["in68"] for x in c) / n, in95=sum(x["in95"] for x in c) / n,
                        median_energy=float(np.median(b)), spread=float((np.quantile(b, .84) - np.quantile(b, .16)) / 2), mean_yield=float(t.mean()), yield_sd=float(t.std())))
    return out


def main(folder):
    boxes = {}
    for f in sorted(glob.glob(folder + "/box_toys_*.json")):
        r = json.load(open(f))
        boxes[str(r["N"])] = {k: v if not isinstance(v, list) else dict(n=len(v), mean=float(np.mean(v)), sd=float(np.std(v))) for k, v in r.items()}
    r = dict(null=null(folder), coverage=coverage(folder), boxes=boxes)
    json.dump(r, open(folder + "/summary.json", "w"), indent=1)
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
