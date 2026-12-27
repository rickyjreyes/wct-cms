"""Post hoc: where does the structureless model miss the data?  Ratio data/model in mass bands, by isolation;
and the comparison Q2 for every variant of the plane fit instead of the primary one only.  python tail.py"""
from __future__ import annotations

import json

import numpy as np

from collective import VARIANTS, cells, fitted, per_file, summary, total
from mechanism import LABELS
from plane_fit import LNM
from protocol_c import AUDIT, planes

BANDS = [4, 6, 8.4, 12, 15, 20, 25, 30, 40, 50, 60, 70, 75]


def bands(N, p):
    m, M = np.exp(LNM), p.full()
    return [float(N[u].sum() / M[u].sum()) if (u := p.use & (m >= a) & (m < b)).any() else None for a, b in zip(BANDS, BANDS[1:])]


def main():
    Z, out = planes(AUDIT / "validation/plane", LABELS), dict(edges=BANDS)
    for name, sign, kind in (("same sign", "ss", ("iso", "non")), ("opposite sign", "os", ("iso", "non")), ("opposite sign, not isolated", "os", ("non",)), ("opposite sign, isolated", "os", ("iso",))):
        N = sum(cells(z, sign, kind) for z in Z)
        p, q = fitted(N)
        out[name] = dict(data_over_model=bands(N, p), chi2_ndf=q["chi2"] / q["ndf"], locked=q["locked"], error=q["error"], quadrature=q["quadrature"])
    out["Q2 by variant"] = {}
    for sign in ("ss", "os"):
        N = total(Z, sign)
        rows = [dict(limits=r, degree=d, **summary(per_file(Z, sign, fitted(N, r, d)[0], N))) for r, d in VARIANTS]
        out["Q2 by variant"][sign] = [{k: r[k] for k in ("limits", "degree", "data_locked", "model_locked", "data_best_k", "model_best_k", "correlation", "rms_data", "rms_difference")} for r in rows]
    (AUDIT / "validation/tail.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    r = main()
    print(r["edges"])
    for k, v in r.items():
        if k == "Q2 by variant":
            for g, rows in v.items():
                print(g, [(a["limits"], a["degree"], round(a["data_locked"], 3), round(a["model_locked"], 3), round(a["correlation"], 3)) for a in rows])
        elif k != "edges":
            print(k, [None if x is None else round(x, 3) for x in v["data_over_model"]], round(v["chi2_ndf"], 2), round(100 * v["locked"], 2), round(100 * v["error"], 2), round(100 * v["quadrature"], 2))
