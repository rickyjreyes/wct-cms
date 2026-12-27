"""Historical CMS results recomputed from the archived masses, and the same pipeline with all entries of the four files.
Writes audit/2026-12-26-geometry/history/history.json.  Not part of the Protocol B freeze (descriptive)."""
from __future__ import annotations

import json

import numpy as np

from constrained import load
from spectra import OMEGA, PHASE, best_k, histogram, locked, masses, residual, scan
from study import AUDIT, DEV


def row(c, n, degree, limits=(2, 120)):
    x, r, _, _ = residual(c, n, degree)
    use = (np.exp(x) > limits[0]) & (np.exp(x) < limits[1])
    x, r = x[use], r[use]
    q, (k, qk, _) = locked(x, r), best_k(x, r)
    fq, ph = scan(x, r, np.array([OMEGA]))
    return dict(degree=degree, locked_amplitude=float(q["amplitude"]), locked_q=float(q["q"]), free_phase_gain=float(fq[0]), phase=float(ph[0]), best_k=k, best_k_gain=qk, rms=float(r.std()))


def main():
    out = dict(k0=OMEGA, phase=PHASE, published=dict(H1=75.76163387697034, H2=118.91483403371683, G1=115.8921026429847, G2=126.28323995422409), first_100k={}, all_entries={}, selections={}, range_scan={})
    for l in DEV:
        c, n, _ = histogram(masses(l))
        out["first_100k"][l] = [row(c, n.astype(float), d) for d in (3, 5, 6, 7, 8, 9, 10, 12, 16)]
        out["range_scan"][l] = {f"{a}-{b}": row(c, n.astype(float), 7, (a, b)) for a, b in ((2, 120), (2, 80), (12, 120), (2, 12))}
        z = load(AUDIT / f"histograms/mass/{l}.npz")
        out["all_entries"][l] = [row(c, z["all_os"].astype(float), d) for d in (5, 6, 7, 8, 9, 10, 12)]
        out["selections"][l] = {k: row(c, z[k].astype(float), 7) for k in ("all_os", "all_ss", "main_os", "plateau_os", "anti_os")}
    (AUDIT / "history").mkdir(exist_ok=True)
    (AUDIT / "history/history.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    r = main()
    for part in ("first_100k", "all_entries"):
        for l, v in r[part].items():
            print(part, l, " ".join(f"d{a['degree']}: A={a['locked_amplitude']:.2f} Q={a['locked_q']:.1f} free={a['free_phase_gain']:.1f} k*={a['best_k']:.2f};" for a in v))
    for l in r["selections"]:
        print(l, {k: (round(a["locked_amplitude"], 2), round(a["locked_q"]), round(a["best_k"], 2), round(a["phase"], 2)) for k, a in r["selections"][l].items()}, {k: round(a["locked_q"], 1) for k, a in r["range_scan"][l].items()})
