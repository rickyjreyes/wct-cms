"""Softest levels of solved uncharged rings near the change of sign of the bending stiffness: for which s does a ring of n turns stop buckling?

omega^2 of the levels with two, three and four waves at three meshes, line in h^2. Negative: the ring at rest is a saddle and buckles.
python boundary_rings.py out.json n m2 s1,s2,... [factor on all three meshes]
python boundary_rings.py summary folder                       # limits with errors and the s where the first level crosses zero -> folder/summary.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigsh

import coupled_ring as frozen
from coupled_ring_fixed import Repaired
from realform import lu, real


LEVELS = {"2+": (2, 1, 7.2), "2-": (2, -1, 12.), "3+": (3, -1, 72.), "3-": (3, 1, 57.6), "4-": (4, -1, 240.), "4+": (4, 1, 3600 / 17)}


frozen.splu = lu


def soft(g, p, par, guess):
    """The lowest level, searched from below zero (sectors.py counts negative directions by pivots where it matters)."""
    K, M = real(*g.forms(p, par)[:2])
    f = lu(K - guess * M)
    return float(eigsh(K, k=2, M=M, sigma=guess, OPinv=LinearOperator(K.shape, f.solve, dtype=float))[0].min())


def main(out, n, m2, ss, finer=1.):
    n, m2, rows = int(n), float(m2), []
    for s in (float(v) for v in ss.split(",")):
        t = frozen.line(s, m2)
        B = t.bending()["B"]
        hs = [q * min(1., (s / .5) ** .5) for q in (.16 * float(finer), .125 * float(finer), .1 * float(finer))]
        r = []
        for h in hs:
            g = Repaired(t, n, h, 0., 5., 2.).solve()
            u = B / (t.E * g.R0 ** 4)
            r.append(dict(h=h, E=g.E, R=g.R, **{k: soft(g, p, par, -abs(a * u) - 1e-3) for k, (p, par, a) in LEVELS.items()}))
        x = np.array(hs) ** 2
        lim = {k: float(np.polyfit(x, [q[k] for q in r], 1)[1]) for k in LEVELS}
        rows.append(dict(s=s, B=B, thin={k: a * u for k, (_, _, a) in LEVELS.items()}, limit=lim, energy=float(np.polyfit(x, [q["E"] for q in r], 1)[1]), meshes=r))
        print(n, m2, s, "B %.3f" % B, {k: "%.5f (thin %.5f)" % (lim[k], rows[-1]["thin"][k]) for k in lim}, flush=True)
        json.dump(dict(n=n, m2=m2, rows=rows), open(out, "w"), indent=1)


def limits(row):
    """Limit h -> 0 of every level: line through three meshes; error: distance to the line through the two finest."""
    x = np.array([m["h"] for m in row["meshes"]]) ** 2
    out = {}
    for k in LEVELS:
        y = [m[k] for m in row["meshes"]]
        a, b = np.polyfit(x, y, 1)[1], np.polyfit(x[-2:], y[-2:], 1)[1]
        out[k] = (float(a), float(abs(a - b)))
    return out


def summary(folder):
    out, best = [], {}
    for f in sorted(Path(folder).glob("*_m*.json"), key=lambda f: f.name.startswith("fine")):                            # finer meshes replace the coarser ones
        d = json.loads(f.read_text())
        for r in d["rows"]:
            best[d["n"], d["m2"], r["s"]] = dict(s=r["s"], B=r["B"], h=[m["h"] for m in r["meshes"]], levels=limits(r), finest={k: r["meshes"][-1][k] for k in LEVELS})
    for n, m2 in sorted({k[:2] for k in best}):
        rows = [best[k] for k in sorted(best) if k[:2] == (n, m2)]
        cross = None
        for a, b in zip(rows, rows[1:]):
            gone = [k for k in LEVELS if a["levels"][k][0] < 0]
            if gone and all(q[0] > 0 for q in b["levels"].values()):  # every level must be positive: the one that crosses zero at the largest s decides
                w, at = b["s"] - a["s"], []
                for k in gone:
                    (u, du), (v, dv) = a["levels"][k], b["levels"][k]
                    near = sorted(rows, key=lambda r: abs(r["s"] - (a["s"] + b["s"]) / 2))[:4]          # curve through up to four neighbours; its distance to the chord counts as error
                    c = np.polyfit([r["s"] - a["s"] for r in near], [r["levels"][k][0] for r in near], len(near) - 1)
                    z, chord = a["s"] + brentq(lambda x: np.polyval(c, x), 0., w), a["s"] - u * w / (v - u)
                    at.append((z, w * (abs(v) * du + abs(u) * dv) / (v - u) ** 2 + abs(z - chord), k))
                z = max(at)
                cross = dict(level=z[2], s=z[0], error=z[1], between=[a["s"], b["s"]])
        out.append(dict(n=n, m2=m2, rows=rows, crossing=cross))
    (Path(folder) / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        for d in summary(sys.argv[2]):
            print(d["n"], d["m2"], d["crossing"])
            for r in d["rows"]:
                print("   s", r["s"], "B %+.3f" % r["B"], {k: "%.3f +- %.3f" % (1e3 * a, 1e3 * b) for k, (a, b) in r["levels"].items()})
    else:
        main(*sys.argv[1:])
