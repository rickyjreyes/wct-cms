"""Templates of the constrained background with pair-pT calibration at the Z peak.

python templates.py cache OUT.npz IN.npz [IN.npz ...]     2D histograms (mass bin, pair pT) of the isolated and anti-isolated plateau selections
The simulated pair-pT spectrum is corrected with the data/simulation ratio measured in 80 < m < 100 GeV, a window that the mass fits never use.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from events import Muons
from histos import MAIN
from spectra import histogram

QT = np.r_[np.arange(0, 20, 2), np.arange(20, 40, 4), 40, 50, 60, 80, 100, 150, 1e9]  # GeV
EDGES = np.geomspace(2, 120, 351)
CUTS = {"20_10": (20, 10), "25_15": (25, 15)}


def cache(M):
    i, j = M.pairs()
    main = M.bits(*MAIN)[M.owner[i]]
    i, j = i[main], j[main]
    m, sign = M.pair_mass(i, j), M.q[i] * M.q[j]
    px, py = (M.pt[i] * f(M.phi[i]) + M.pt[j] * f(M.phi[j]) for f in (np.cos, np.sin))
    qt = np.hypot(px, py)
    lo, hi = np.minimum(M.pt[i], M.pt[j]), np.maximum(M.pt[i], M.pt[j])
    isos = {"iso": np.maximum(M.iso[i], M.iso[j]) < 0.15, "anti": np.minimum(M.iso[i], M.iso[j]) > 0.25}
    out = {}
    for c, (h, l) in CUTS.items():
        for s, ok in isos.items():
            for t, v in (("os", -1), ("ss", 1)):
                b = ok & (hi > h) & (lo > l) & (sign == v)
                out[f"{c}_{s}_{t}"] = np.histogram2d(m[b], qt[b], [EDGES, QT])[0].astype(np.int32)
    return out


def main(out, *files):
    total, meta = {}, []
    for f in files:
        M = Muons(f)
        for k, v in cache(M).items():
            total[k] = total.get(k, 0) + v
        meta.append({k: M.meta[k] for k in ("url", "start", "stop", "entries_in_file", "certified", "mc")})
    np.savez_compressed(out, meta=json.dumps(meta), **total)


if __name__ == "__main__":
    main(*sys.argv[2:])
