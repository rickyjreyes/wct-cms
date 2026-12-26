"""Pairs, event mixing and trigger selections from the compact muon files of extract.py"""
from __future__ import annotations

import json

import numpy as np


class Muons:
    def __init__(self, path):
        with np.load(path) as z:
            self.meta = json.loads(str(z["meta"]))
            self.n, self.run, self.event, self.trigger = z["n"].astype(int), z["run"], z["event"], z["trigger"]
            self.pt, self.eta, self.phi, self.mass, self.q, self.iso = (z[f"Muon_{k}"] for k in ("pt", "eta", "phi", "mass", "charge", "pfRelIso04_all"))
        self.first = np.r_[0, np.cumsum(self.n)[:-1]]
        self.owner = np.repeat(np.arange(len(self.n)), self.n)

    def bits(self, *names):
        """Any trigger whose name contains one of the strings"""
        use = [i for i, t in enumerate(self.meta["triggers"]) if any(s in t for s in names)]
        return (self.trigger & sum(np.uint64(1) << np.uint64(i) for i in use)) != 0

    def pairs(self):
        """All pairs i < j within an event"""
        i, j = [], []
        for k in range(2, int(self.n.max()) + 1):
            f = self.first[self.n == k]
            a, b = np.triu_indices(k, 1)
            i.append((f[:, None] + a).ravel()); j.append((f[:, None] + b).ravel())
        return np.concatenate(i), np.concatenate(j)

    def pair_mass(self, i, j):
        """float32 four-vector arithmetic as in the historical code path"""
        E = p = 0
        vec = []
        for a in (i, j):
            pt, eta, phi, m = self.pt[a], self.eta[a], self.phi[a], self.mass[a]
            px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
            vec.append((np.sqrt(px * px + py * py + pz * pz + m * m), px, py, pz))
        E, x, y, z = (u + v for u, v in zip(*vec))
        return np.sqrt(np.maximum(E * E - x * x - y * y - z * z, 0))

    def mixed(self, rng, rounds=20, select=None):
        """Opposite-sign pairs of muons from different events: single-muon kinematics and charge kept, all correlation removed"""
        idx = np.arange(len(self.pt)) if select is None else np.flatnonzero(select)
        out = []
        for _ in range(rounds):
            j = rng.permutation(idx)
            ok = (self.owner[idx] != self.owner[j]) & (self.q[idx] * self.q[j] < 0)
            out.append(self.pair_mass(idx[ok], j[ok]))
        return np.concatenate(out)
