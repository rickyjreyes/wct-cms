"""Post hoc: how far the result for isolated muons reaches into the historical selection (all triggers, no isolation, 2 to 120 GeV)."""
from __future__ import annotations

import json

import numpy as np

from constrained import CENTERS, RANGE, Fit, load, wave
from posthoc import LABELS, new_data
from spectra import OMEGA, best_k, locked, residual, scan
from study import AUDIT, Linear, cheb, full, templates


def pipeline(counts, floor=2.0):
    """Historical degree-7 pipeline; per-event size of the locked wave above `floor` GeV"""
    x, r, B, keep = residual(CENTERS, counts, 7)
    g, u, s = wave()[0][keep], wave()[1][keep], np.sqrt(B[keep])
    b = np.exp(x) > floor
    e = np.linalg.lstsq((np.c_[g, u, np.ones(len(g))] * s[:, None])[b], r[b], rcond=None)[0]
    _, ph = scan(x, r, np.array([OMEGA]))
    return dict(locked_q=float(locked(x, r)["q"]), locked_fraction=float(e[0]), quadrature_fraction=float(e[1]), phase=float(ph[0]), best_k=best_k(x, r)[0])


def main():
    n, hf, _ = new_data()
    M = [load(AUDIT / f"prospective/mass/{l}.npz") for l in LABELS]
    every = sum(z["all_os"] for z in M).astype(float)
    rest = every - n
    f = Fit(n, templates()[1], hf, 2).run()
    model = full(f)
    edges = [12, 15, 20, 30, 40, 50, 60, 80, 100, 120]
    share = {f"{a}-{b}": float(n[(CENTERS >= a) & (CENTERS < b)].sum() / every[(CENTERS >= a) & (CENTERS < b)].sum()) for a, b in zip(edges, edges[1:])}
    swapped = np.where(RANGE, rest + model, every)  # waveless model in place of the isolated pairs
    out = dict(isolated_share_of_historical_selection=share, share_in_fit_range=float(n[RANGE].sum() / every[RANGE].sum()),
               historical_pipeline=dict(data=pipeline(every), isolated_part_replaced_by_waveless_model=pipeline(swapped), data_above_12=pipeline(every, 12), replaced_above_12=pipeline(swapped, 12)),
               polynomial_7_on_isolated={})
    for name, y in (("data", n), ("waveless model", model)):
        p = Linear(y, cheb(7))
        r = y[RANGE] / p.mu - 1
        w = p.mu / p.mu.sum()
        A = np.c_[wave()[0][RANGE], wave()[1][RANGE], np.ones(RANGE.sum())] * np.sqrt(w)[:, None]
        e = np.linalg.lstsq(A, r * np.sqrt(w), rcond=None)[0]
        out["polynomial_7_on_isolated"][name] = dict(joint_fit_locked=float(p.linear(wave()[:1])[0][0]), residual_locked=float(e[0]), residual_quadrature=float(e[1]))
    a, b = (y[RANGE] / Linear(y, cheb(7)).mu - 1 for y in (n, model))
    out["polynomial_7_on_isolated"]["correlation_of_residuals"] = float(np.corrcoef(a, b)[0, 1])
    (AUDIT / "prospective/reach.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
