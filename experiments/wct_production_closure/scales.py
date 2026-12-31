"""Masses, levels and lifetimes of the lightest rings the action allows once the charged quantum has a given mass m (GeV). Unit charge.

Inputs: s, m2 (shape of the action), g (gauge coupling), m = sqrt(m2) g F. All of (s, m2, g) come from the coupling scan; no fitted number.
M = n K0 F/g, R = n/(q g F), I = e K0 F/(2 pi g), mu = pi R^2 I (Gaussian: e^2 = alpha), levels E^2 = (a + b x) B/(U R^4) in thin-ring order.
Widths of the first study: 2-: (2/5) mu^2 k^5 z^2, 2+: (13/840) mu^2 k^7 R^2 y^2, 3+: (2/105) mu^2 k^7 R^2 z^2, 3-: (1/1701) mu^2 k^9 R^4 y^2,
z^2 = 1/(2 M k), y^2 = z^2/(1 + 1/p^2). Finite-size corrections (tens of percent at n = 4) are left out: these are orders of magnitude.
"""
import json
import sys
from pathlib import Path

import numpy as np

from coupled_ring import charge, line
from loop_field import levels

ALPHA = 1 / 137.036
HBAR = 6.582e-25                                                      # GeV s
WIDTH = {"2-": (2 / 5, 5, 0), "2+": (13 / 840, 7, 2), "3+": (2 / 105, 7, 2), "3-": (1 / 1701, 9, 4)}


def ring(t, B, g, m, n):
    F = m / (t.m2 ** .5 * g)
    K0 = 2 * np.pi * t.E / t.q
    M, R = n * K0 * F / g, n / (t.q * g * F)
    x = 4 * np.pi * ALPHA / g ** 2 / charge(t, B, n, 1.)
    unit = B / t.E / (n / t.q) ** 4 * (g * F) ** 2
    mu2 = (np.pi * R * R) ** 2 * ALPHA * (K0 * F / (2 * np.pi * g)) ** 2
    out = dict(n=n, M=M, pair_threshold=2 * M, R_fm=.19733 * R, x=x, rotor=1 / (M * R * R), levels={})
    table, _ = levels(3)
    for k, (a, b, _) in table.items():
        E = float((unit * (float(a) + float(b) * x)) ** .5)
        c, pw, rp = WIDTH[k]
        plane = k in ("2+", "3-")
        amp = 1 / (2 * M * E) / (1 + 1 / int(k[0]) ** 2 if plane else 1)
        G = c * mu2 * E ** pw * R ** rp * amp
        out["levels"][k] = dict(E=E, width=G, lifetime_s=HBAR / G, below_quantum=bool(E < m))
    return out


def main(out, region):
    rows = []
    best = min((x for p in sorted(Path(region).glob("region_*.json")) for x in json.load(open(p))), key=lambda x: x["mass_over_quantum"])
    safe = next(v for v in json.loads((Path(region).parent / "production/cutoff_window.json").read_text())["rows"] if v["k"] == 4)["at"]      # cutoff at least 4 m
    for s, m2, g, tag in ((best["s"], best["m2"], best["g_max"], "lightest rings"), (1., .1, 1., "weak coupling"), (safe["s"], safe["m2"], safe["g"], "lightest rings with E_U >= 4 m")):
        t = line(s, m2)
        B = t.bending()["B"]
        for m in (510., 1000.):
            rows.append(dict(tag=tag, s=s, m2=m2, g=g, m=m, F=m / m2 ** .5 / g, rings=[ring(t, B, g, m, n) for n in (4, 6, 10)]))
    json.dump(rows, open(out, "w"), indent=1)
    return rows


if __name__ == "__main__":
    for r in main(*sys.argv[1:]):
        print({k: v for k, v in r.items() if k != "rings"})
        for q in r["rings"]:
            print("  n", q["n"], "M %.3g GeV  R %.2g fm  x %.3g rotor %.3g GeV" % (q["M"], q["R_fm"], q["x"], q["rotor"]), {k: "%.3g GeV %.1e s" % (v["E"], v["lifetime_s"]) for k, v in q["levels"].items()})
