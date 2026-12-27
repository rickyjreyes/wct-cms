"""Post hoc: which part of the structureless model produces the apparent wave?  python mechanism.py

The fitted a(y) (thresholds, momentum spectrum) or b(v) (angles) is replaced by a weighted cubic, the rest is kept, and the
result goes through the historical pipeline file by file.  Also: what Q2 would have shown with a real 12.3% wave in the pairs.
"""
from __future__ import annotations

import json

import numpy as np

from collective import fitted, inject, per_file, pipeline, reweighted, summary, total
from plane_fit import VC, YC
from protocol_c import AUDIT, HISTORICAL, planes

LABELS = [f"{p}{i:02d}" for p in "HG" for i in range(6, 12)]


def cubic(x, y, w):
    return np.polyval(np.polyfit(x, y, 3, w=np.sqrt(w)), x)


def variant(p, smooth_y, smooth_v):
    c = p.coef.copy()
    ri, rj = np.unique(p.i), np.unique(p.j)
    if smooth_y:
        c[:p.ni] = cubic(YC[ri], c[:p.ni], np.bincount(p.ii, p.mu, p.ni))
    if smooth_v:
        c[p.ni:p.ni + p.nj] = cubic(VC[rj], c[p.ni:p.ni + p.nj], np.bincount(p.jj, p.mu, p.nj))
    out = np.zeros(p.shape)
    out[p.use] = np.exp(p.apply(c, p.C))
    return out * p.mu.sum() / out.sum()


def main():
    Z, out = planes(AUDIT / "validation/plane", LABELS), {}
    for sign in ("ss", "os"):
        N = total(Z, sign)
        p, _ = fitted(N)
        r = {}
        for name, a, b in (("full model", 0, 0), ("smooth momentum part", 1, 0), ("smooth angular part", 0, 1), ("both smooth", 1, 1)):
            M = variant(p, a, b)
            q = [pipeline(reweighted(z[f"{sign}_key"], z[f"{sign}_n"], N, M, p.use)[0])[0] for z in Z]
            r[name] = {k: float(np.median([x[k] for x in q])) for k in ("locked", "quadrature", "size", "best_k")}
        J = inject(Z, sign, HISTORICAL)
        K = sum(z["cells"] for z in J)
        s = summary(per_file(J, sign, fitted(K)[0], K))
        share = float(p.n.sum() / N.sum())
        out[sign] = dict(models=r, share_of_pairs_from_model=share, with_injected_wave=dict(data=s["data_locked"], model=s["model_locked"], correlation=s["correlation"], would_pass_Q2=bool(abs(s["data_locked"] - s["model_locked"]) <= 0.04 and s["correlation"] >= 0.85)))
    (AUDIT / "validation/mechanism.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
