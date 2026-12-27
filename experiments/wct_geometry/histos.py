"""Pair-mass histograms (350 logarithmic bins, 2 to 120 GeV) for every selection used later: python histos.py OUT.npz IN.npz [IN.npz ...]

all       historical selection                    main      Mu17+Mu8 isolated-track dimuon triggers only
plateau   main, pT > 20/10 GeV                    iso       plateau, both muons with relative isolation < 0.15
anti      plateau, both muons with isolation > 0.25 (heavy-flavour control)
*_os, *_ss  opposite and same sign.  *_first100k: first 100,000 entries of the file, as in the historical runs
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from events import Muons
from spectra import histogram

MAIN = ("Mu17_TrkIsoVVL_Mu8_TrkIsoVVL", "Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL")


def histograms(M):
    i, j = M.pairs()
    m, sign = M.pair_mass(i, j), M.q[i] * M.q[j]
    main = M.bits(*MAIN)[M.owner[i]]
    lo, hi = np.minimum(M.pt[i], M.pt[j]), np.maximum(M.pt[i], M.pt[j])
    plateau = main & (hi > 20) & (lo > 10)
    iso = plateau & (np.maximum(M.iso[i], M.iso[j]) < 0.15)
    anti = plateau & (np.minimum(M.iso[i], M.iso[j]) > 0.25)
    out = {}
    for name, ok in (("all", np.ones(len(m), bool)), ("main", main), ("plateau", plateau), ("iso", iso), ("anti", anti)):
        for s, t in ((-1, "os"), (1, "ss")):
            out[f"{name}_{t}"] = histogram(m[ok & (sign == s)])[1].astype(np.int64)
    return out


def main(out, *files):
    total, meta = {}, []
    for f in files:
        M = Muons(f)
        for k, v in histograms(M).items():
            total[k] = total.get(k, 0) + v
        meta.append({k: M.meta[k] for k in ("url", "start", "stop", "entries_in_file", "certified", "mc")})
    np.savez_compressed(out, meta=json.dumps(meta), **total)
    print(Path(out).name, len(files), {k: int(v.sum()) for k, v in total.items()})


if __name__ == "__main__":
    main(*sys.argv[1:])
