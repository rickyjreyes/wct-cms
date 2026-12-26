"""Everything that follows from the operator without looking at a CMS spectrum: python run_geometry.py --out DIR"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from geometry import (circle_levels, ellipse, frequency, polarization_average, rayleigh, sample_curve, spectrum, torus_curve)
from quarkonium import POTENTIALS, STATES, rest_energies

K0, PHI0 = 7.025825825825827, -0.2313916852932179
K_RANGE = (3.1, 30.0)
LOG_RANGE = float(np.log(120 / 2))


def symbolic():
    """Exact statements; each entry must be True."""
    k, t, a, b, c = sp.symbols("kappa tau a b c", real=True)
    T, N, B = sp.eye(3).col(0), sp.eye(3).col(1), sp.eye(3).col(2)
    dT, dN, dB = k * N, -k * T + t * B, -t * N
    sq = lambda v: sp.expand((v.T * v)[0])
    l1, l2, C, beta, n, g = sp.symbols("l1 l2 C beta n g", positive=True)
    kn = lambda x, y, p: 2 * sp.pi * n / (p * sp.log(y / x))
    m = sp.Symbol("m", integer=True)
    out = {
        "unpolarized frame field gives 2/3 (kappa^2+tau^2)": sp.simplify((sq(dT) + sq(dN) + sq(dB)) / 3 - sp.Rational(2, 3) * (k**2 + t**2)) == 0,
        "transverse polarization gives kappa^2/2 + tau^2": sp.simplify((sq(dN) + sq(dB)) / 2 - (k**2 / 2 + t**2)) == 0,
        "longitudinal polarization gives kappa^2": sp.simplify(sq(dT) - k**2) == 0,
        "general polarization gives b^2(k^2+t^2)+(a k-c t)^2": sp.simplify(sq(a * dT + b * dN + c * dB) - b**2 * (k**2 + t**2) - (a * k - c * t) ** 2) == 0,
        "frame field is orthogonal to its derivative": sp.simplify(((a * T + b * N + c * B).T * (a * dT + b * dN + c * dB))[0]) == 0,
        "E0 = hbar c sqrt(lambda) means beta = 1/2 in ln m and 1 in ln m^2": sp.diff(sp.log(sp.sqrt(l1)), l1) * l1 == sp.Rational(1, 2),
        "a common dilation leaves k_n unchanged": sp.simplify(sp.expand_log(kn(l1 / g**2, l2 / g**2, beta) - kn(l1, l2, beta), force=True)) == 0,
        "one loop is no geometric progression: lambda_(m+1)/lambda_m -> 1": sp.limit(((m + 1) ** 2 + sp.Rational(2, 3)) / (m**2 + sp.Rational(2, 3)), m, sp.oo) == 1,
    }
    return {k: bool(v) for k, v in out.items()}


def sqrt6():
    """m^2 + w = 6 (m'^2 + w).  With X = 2m, Y = 2m' (periodic: both even, antiperiodic: both odd): X^2 - 6 Y^2 = 20 w."""
    rows = []
    for name, w, parity in (("spin 1 unpolarized", sp.Rational(2, 3), 0), ("spin 1 transverse", sp.Rational(1, 2), 0), ("spin 1 longitudinal", sp.Integer(1), 0),
                            ("scalar", sp.Integer(0), 0), ("spin 1/2 locked, antiperiodic", sp.Rational(1, 4), 1),
                            ("spin 3/2 locked, antiperiodic", sp.Rational(5, 4), 1), ("spin 2 locked", sp.Integer(2), 0)):
        rhs = 20 * w
        reason, solvable = None, None
        if not rhs.is_integer:
            solvable, reason = False, "20 w is not an integer"
        else:
            for M in (3, 5, 7, 8, 9, 11, 13, 16, 25, 32, 64):
                R = {(x * x - 6 * y * y) % M for x in range(2 * M) for y in range(2 * M) if x % 2 == parity and y % 2 == parity}
                if int(rhs) % M not in R:
                    solvable, reason = False, f"no solution modulo {M}"
                    break
        hits = [(x / 2, y / 2) for y in range(parity, 400, 2) for x in range(parity, 1000, 2) if x * x - 6 * y * y == rhs and (x or y)]
        if solvable is None:
            solvable = bool(hits)
            reason = f"smallest solution m = {hits[0][0]:g}, m' = {hits[0][1]:g}" if hits else ("infinite descent: only m = m' = 0" if rhs == 0 else "none below 500")
        assert solvable == bool(hits)
        rows.append(dict(field=name, w=str(w), ratio_6_possible=solvable, reason=reason))
    lv = circle_levels(2 / 3, 8)
    pairs = sorted((abs(np.log(lv[j] / lv[i] / 6)), i, j) for i in range(8) for j in range(i + 1, 8))
    near = [dict(m1=i, m2=j, ratio=float(lv[j] / lv[i]), k=float(frequency(lv[i], lv[j]))) for _, i, j in pairs[:4]]
    return dict(circle=rows, nearest_unpolarized_pairs=near, k_of_mass_ratio_sqrt6=float(2 * np.pi / np.log(np.sqrt(6))), k_of_mass_ratio_6=float(2 * np.pi / np.log(6)),
                lambda_ratio_needed_for_k0=float(np.exp(4 * np.pi / K0)), mass_ratio_needed_for_k0=float(np.exp(2 * np.pi / K0)))


def collective(logm, w, k):
    a = np.exp(1j * np.outer(k, logm)) @ (np.asarray(w) / np.sum(w))
    return np.abs(a)


def quarkonia():
    k = np.linspace(*K_RANGE, 26901)
    out = {}
    for pot in POTENTIALS:
        S = rest_energies(pot)
        rec = dict(states=S)
        for kind in ("current", "density"):
            E = {s: S[s][f"E0_{kind}"] for s, _, _ in STATES}
            lr = np.log(E["Upsilon(1S)"] / E["J/psi"])
            names = [s for s, _, _ in STATES]
            wt = [S[s]["R0_squared"] / E[s] ** 2 for s in names]
            c = collective([np.log(E[s]) for s in names], wt, k)
            rec[kind] = dict(log_ratio=float(lr), k_primary=float(2 * np.pi / lr), k_collective=float(k[np.argmax(c)]),
                             k0_phase_of_Jpsi=float(np.angle(np.exp(1j * (K0 * np.log(E["J/psi"]) - PHI0)))),
                             pairs={f"{a}/{b}": float(2 * np.pi / abs(np.log(E[a] / E[b]))) for i, a in enumerate(names) for b in names[:i]})
        out[pot] = rec
    M = [S[s]["pdg"] for s in names]
    psi = rest_energies("cornell")
    c = collective(np.log(M), [psi[s]["R0_squared"] / psi[s]["pdg"] ** 2 for s in names], k)
    out["measured_masses"] = dict(log_ratio=float(np.log(M[2] / M[0])), k_primary=float(2 * np.pi / np.log(M[2] / M[0])), k_collective=float(k[np.argmax(c)]))
    return out


def loops():
    """S3: the dimensionless spectrum of a circle, and what the ratio does when the geometry changes."""
    out = dict(circle={})
    for name, w in (("unpolarized", 2 / 3), ("transverse", 1 / 2), ("longitudinal", 1.0)):
        lv = circle_levels(w, 400)
        k = np.linspace(*K_RANGE, 5381)
        peaks = []
        for lo in np.linspace(-LOG_RANGE, 0, 60):  # logarithm of (lower edge of the window)/(ground state), any loop size
            x = 0.5 * np.log(lv / lv[0])
            use = (x >= lo) & (x <= lo + LOG_RANGE)
            if use.sum() >= 3:
                peaks.append(float(k[np.argmax(collective(x[use], np.exp(-x[use]), k))]))
        x = 0.5 * np.log(lv / lv[0])
        local = 2 * np.pi / np.diff(x)
        out["circle"][name] = dict(k_first_pair=float(frequency(lv[0], lv[1])), collective_peak_median=float(np.median(peaks)), collective_peak_range=[min(peaks), max(peaks)],
                                   local_k_of_successive_modes=[float(v) for v in local[:8]], modes_within_mass_factor_60=int((x <= LOG_RANGE).sum()))
    survey = []
    shapes = [(f"ellipse e={e:.3f}", ellipse(e)) for e in np.linspace(0, 0.98, 50)]
    shapes += [(f"torus knot ({p},{q}) ratio={r:.2f}", torus_curve(p, q, r)) for p, q in ((2, 3), (3, 2), (1, 1), (1, 2)) for r in np.linspace(0.05, 0.9, 18)]
    worst = 0.0
    for name, pos in shapes:
        s, L, kap, tau = sample_curve(pos)
        W = polarization_average("unpolarized", kap, tau)
        val, R, dR = spectrum(L, W, 6, vectors=True)
        kin, pot = rayleigh(R, dR, W)
        worst = max(worst, float(np.max(np.abs(kin + pot - val) / val)))
        lam = val * (L / 2 / np.pi) ** 2
        ks = [float(frequency(val[i], val[j])) for i in range(6) for j in range(i + 1, 6) if val[j] / val[i] > 1.001]
        survey.append(dict(shape=name, lambda_scaled=[float(v) for v in lam], k_first_pair=float(frequency(val[0], val[1])) if val[1] / val[0] > 1.001 else None,
                           potential_share_of_ground_state=float(pot[0] / val[0]), pairs=len(ks), pairs_within_5_percent=int(sum(abs(np.log(x / K0)) < 0.05 for x in ks))))
    out["survey"] = survey
    out["rayleigh_identity_worst_relative_error"] = worst
    first = [s["k_first_pair"] for s in survey if s["k_first_pair"]]
    out["first_pair_range"] = [min(first), max(first)]
    out["shapes_with_some_pair_within_5_percent"] = [sum(s["pairs_within_5_percent"] > 0 for s in survey), len(survey)]
    out["pairs_within_5_percent"] = [sum(s["pairs_within_5_percent"] for s in survey), sum(s["pairs"] for s in survey)]
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    res = dict(target=dict(k0=K0, phase=PHI0), symbolic=symbolic(), sqrt6=sqrt6(), quarkonia=quarkonia(), loops=loops())
    (a.out / "geometry.json").write_text(json.dumps(res, indent=1) + "\n")
    q = res["quarkonia"]
    print(json.dumps(res["symbolic"], indent=1)); print(json.dumps(res["sqrt6"], indent=1))
    for pot, r in q.items():
        if "states" in r:
            for s, g in r["states"].items():
                print(f"{pot:12s} {s:12s} |R0|^2={g['R0_squared']:7.3f} r={g['rms_fm']:.3f} fm  M_Schr={g['schroedinger_mass']:7.3f}  E0 current={g['E0_current']:.3f} density={g['E0_density']:.3f} PDG={g['pdg']:.3f}")
            for kind in ("current", "density"):
                print("   ", kind, {a: (round(b, 4) if not isinstance(b, dict) else {x: round(y, 2) for x, y in b.items()}) for a, b in r[kind].items()})
        else:
            print(pot, r)
    lo = res["loops"]
    print(json.dumps(lo["circle"], indent=1)); print({k: v for k, v in lo.items() if k not in ("circle", "survey")})


if __name__ == "__main__":
    main()
