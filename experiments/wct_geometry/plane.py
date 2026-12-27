"""Kinematic plane of muon pairs.  Exactly:  2 ln m = ln 2 + y + v,   y = ln(pT1 pT2),   v = 2 ln m - ln 2 - y  (= ln(cosh deta - cos dphi) up to the muon mass)

Thresholds, trigger turn-ons and momentum spectra are functions of y; angular acceptance is a function of v.  Structure in the pair MASS runs along y + v = const.
python plane.py OUT.npz IN.npz [IN.npz ...]     2D counts per category: {os,ss}_{iso,non}_{main,other}
"""
from __future__ import annotations

import json
import sys

import numpy as np

from events import Muons
from histos import MAIN

STEP = 0.05
Y = np.arange(2.75, 10.7501, STEP)  # pT1 pT2 from 15.6 GeV^2
V = np.arange(-8.0, 4.5001, STEP)
SIGN = {-1: "os", 1: "ss"}


def planes(M):
    i, j = M.pairs()
    m = M.pair_mass(i, j).astype(float)
    y = np.log(M.pt[i].astype(float) * M.pt[j])
    v = 2 * np.log(np.maximum(m, 1e-6)) - np.log(2) - y
    sign = M.q[i] * M.q[j]
    main = M.bits(*MAIN)[M.owner[i]]
    iso = np.maximum(M.iso[i], M.iso[j]) < 0.15
    ok = (m > 2) & (m < 120)
    out = {}
    for s, t in SIGN.items():
        for a, c in (("iso", iso), ("non", ~iso)):
            for b, d in (("main", main), ("other", ~main)):
                u = ok & (sign == s) & c & d
                out[f"{t}_{a}_{b}"] = np.histogram2d(y[u], v[u], [Y, V])[0].astype(np.int32)
    return out


MASS = np.geomspace(2, 120, 351)  # the historical bins


def triples(M):
    """Occupied (cell, historical mass bin) with counts, per sign: keeps the exact mass of every pair"""
    i, j = M.pairs()
    m = M.pair_mass(i, j).astype(float)
    y = np.log(M.pt[i].astype(float) * M.pt[j])
    v = 2 * np.log(np.maximum(m, 1e-6)) - np.log(2) - y
    sign = M.q[i] * M.q[j]
    a, b, c = np.searchsorted(Y, y, "right") - 1, np.searchsorted(V, v, "right") - 1, np.searchsorted(MASS, m, "right") - 1
    ok = (a >= 0) & (a < len(Y) - 1) & (b >= 0) & (b < len(V) - 1) & (c >= 0) & (c < 350)
    key = (a * (len(V) - 1) + b) * 350 + c
    out = {}
    for s, t in SIGN.items():
        k, n = np.unique(key[ok & (sign == s)], return_counts=True)
        out[t + "_key"], out[t + "_n"] = k.astype(np.int32), n.astype(np.int32)
    return out


def merge(parts, t):
    k = np.concatenate([p[t + "_key"] for p in parts]); n = np.concatenate([p[t + "_n"] for p in parts])
    u, inv = np.unique(k, return_inverse=True)
    return u, np.bincount(inv, n).astype(np.int64)


def main(out, *files):
    total, meta, parts = {}, [], []
    for f in files:
        M = Muons(f)
        parts.append(triples(M))
        for k, h in planes(M).items():
            total[k] = total.get(k, 0) + h
        meta.append({k: M.meta[k] for k in ("url", "start", "stop", "entries_in_file", "certified", "mc")})
    for t in SIGN.values():
        total[t + "_key"], total[t + "_n"] = merge(parts, t)
    np.savez_compressed(out, meta=json.dumps(meta), **total)


if __name__ == "__main__":
    main(*sys.argv[1:])
