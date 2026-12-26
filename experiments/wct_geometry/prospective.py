"""Protocol B: file choice and the single evaluation on unopened CMS data.  Every constant here is frozen by the protocol hash.

python prospective.py choose RECORDS.json                 deterministic list of files (written to audit/.../protocol_b_files.json)
python prospective.py evaluate FOLDER PAPER.txt OUT.json  FOLDER: pairpt/<label>.npz, mass/<label>.npz, first/<label>.npz of the chosen files
python prospective.py rehearse OUT.json                   same code, H1+G1 as development and H2+G2 as evaluation (all already open)
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import xlogy

import unfolded
from constrained import CENTERS, RANGE, WIDTHS, X, Fit, load, wave
from spectra import OMEGA, residual
from study import AUDIT, DEV, HISTORICAL, K_GEO, Linear, cheb, full, spline, templates

OPENED = ("127C", "183B", "05DD", "209D")  # file-name prefixes of H1, H2, G1, G2
RECORDS = {"H": 30555, "G": 30522}
PER_RECORD = 6
SYSTEMATIC = 0.03  # on a fractional amplitude: spread between pT thresholds and background degrees in the development files
E0_UPSILON, E0_WIDTH = 2.425, 0.011  # GeV, Protocol A result; relative mass resolution


def choose(files):
    """files: {period: [file name]}; the first six of each period in the order of SHA-256(file name)"""
    return {p: sorted((f for f in v if not f.startswith(OPENED)), key=lambda f: hashlib.sha256(f.encode()).hexdigest())[:PER_RECORD] for p, v in files.items()}


def recurrence(counts):
    """Frozen frequency and phase in the historical pipeline: amplitude, z = amplitude/error (unit Pearson errors), and fractional size"""
    x, r, B, keep = residual(CENTERS, counts.astype(float), 7)
    g = wave()[0][keep]
    A = np.c_[g, np.ones(len(g))]
    C = np.linalg.inv(A.T @ A)
    a = C @ A.T @ r
    s = np.sqrt(B[keep])
    f = np.linalg.lstsq(np.c_[g, wave()[1][keep], np.ones(len(g))] * s[:, None], r, rcond=None)[0]
    return dict(amplitude=float(a[0]), z=float(a[0] / np.sqrt(C[0, 0])), fraction=float(f[0]))


def deviance(n, shape):
    mu = shape * n.sum() / shape.sum()
    return float(2 * np.sum(mu - n + xlogy(n, n / mu)))


def predictors(n, dy, hf):
    """Spectral shapes fitted to the development files; only their total is adjusted later"""
    base = Fit(n, dy, hf, 2).run()
    out = {"conventional": full(base)[RANGE]}
    for name, w in (("conventional + frozen wave", wave()[:1]), ("conventional + frozen frequency, free phase", wave()), ("conventional + geometric wave", wave(K_GEO, 0.0))):
        out[name] = full(Fit(n, dy, hf, 2, w).run(np.r_[base.p, np.zeros(len(w))]))[RANGE]
    for name, d in (("polynomial, degree 7", cheb(7)), ("spline, 16 intervals", spline(16)), ("spline, 24 intervals", spline(24))):
        out[name] = Linear(n, d).mu
    e = {}
    for k in np.arange(3.1, 20.01, 0.1):  # control frequencies
        if abs(k - K_GEO) > 0.5:
            e[round(float(k), 2)] = full(Fit(n, dy, hf, 2, wave(k, 0.0)).run(np.r_[base.p, 0.0, 0.0]))[RANGE]  # same fit as the geometric wave
    return out, e


def line(counts):
    """Narrow line at the predicted rest energy of Upsilon(1S) in the full opposite-sign spectrum, cubic background in 2.05 to 2.85 GeV"""
    use = (CENTERS > 2.05) & (CENTERS < 2.85)
    x = 2 * (X - np.log(2.05)) / np.log(2.85 / 2.05) - 1
    P = np.polynomial.chebyshev.chebvander(x, 3)
    f = Linear(counts, P, use=use)
    peak = np.exp(-0.5 * ((CENTERS / E0_UPSILON - 1) / E0_WIDTH) ** 2)
    e, s, _ = f.linear([peak])
    background = np.interp(E0_UPSILON, CENTERS[use], f.mu / WIDTHS[use])
    jpsi = counts[(CENTERS > 2.95) & (CENTERS < 3.25)].sum()
    to_events = background * E0_WIDTH * E0_UPSILON * np.sqrt(2 * np.pi) / jpsi
    return dict(chi2=f.chi2, ndf=f.ndf, height_over_background=float(e[0]), error=float(s[0]), z=float(e[0] / s[0]), yield_over_jpsi=float(e[0] * to_events), yield_over_jpsi_error=float(s[0] * to_events))


def constrained(n, dy, hf):
    out = {}
    for d in (1, 2, 3, 4):
        f = Fit(n, dy, hf, d).run()
        e, s, _ = f.linear(wave()[:1])
        err = float(np.hypot(s[0], SYSTEMATIC))
        out[f"d={d}"] = dict(chi2=f.chi2, ndf=f.ndf, amplitude=float(e[0]), statistical=float(s[0]), total=err, z_wave=float(e[0] / err), z_exclusion=float((HISTORICAL - e[0]) / err),
                             polynomial7_model=float(Linear(full(f), cheb(7)).linear(wave()[:1])[0][0]))
    return out


def evaluate(new, dev, first=None, mass=None, paper=None, folder=None):
    n0, dy, hf0, _ = templates(labels=dev)
    D = [load(Path(folder) / f"pairpt/{l}.npz") for l in new]
    n = sum(d["20_10_iso_os"] for d in D).sum(1).astype(float)
    hf = sum(d["20_10_anti_os"] for d in D).sum(1).astype(float)
    out = dict(files=list(new), pairs=int(n[RANGE].sum()))
    if first:
        r = {l: recurrence(load(Path(folder) / f"first/{l}.npz")["all_os"]) for l in new}
        out["P1"] = dict(files=r, passed=int(sum(v["z"] > 5 for v in r.values())), required=int(np.ceil(len(new) * 10 / 12)))
        out["P1"]["result"] = "RECURS" if out["P1"]["passed"] >= out["P1"]["required"] else "DOES NOT RECUR"
    c = constrained(n, dy, hf)
    out["P2"] = dict(fits=c, result="WAVE SUPPORTED" if all(v["z_wave"] >= 5 and v["amplitude"] >= HISTORICAL / 2 for v in c.values()) else "HISTORICAL SIZE EXCLUDED" if all(v["z_exclusion"] >= 3 for v in c.values()) else "INCONCLUSIVE")
    p7 = Linear(n, cheb(7)).linear(wave()[:1])
    m7 = Linear(full(Fit(n0, dy, hf0, 2).run()), cheb(7)).linear(wave()[:1])[0][0]
    out["P3"] = dict(data=float(p7[0][0]), error=float(p7[1][0]), conventional_prediction=float(m7), result="PREDICTED BY CONVENTIONAL PHYSICS" if abs(p7[0][0] - m7) <= 0.05 else "NOT PREDICTED")
    shapes, controls = predictors(n0, dy, hf0)
    y = n[RANGE]
    dev_ = {k: deviance(y, v) for k, v in shapes.items()}
    con = np.array([deviance(y, v) for v in controls.values()])
    gain = {k: dev_["conventional"] - v for k, v in dev_.items()}
    best = float(list(controls)[int(np.argmin(con))])
    rank = float(np.mean(dev_["conventional"] - con >= gain["conventional + geometric wave"]))
    out["P4"] = dict(deviance=dev_, bins=int(RANGE.sum()), gain_over_conventional=gain, control_frequencies=len(con), best_control=best, control_gain_quantiles=np.quantile(dev_["conventional"] - con, [0, 0.25, 0.5, 0.75, 1]).tolist(), fraction_of_controls_at_least_as_good=rank,
                     result="GEOMETRY ADDS INFORMATION" if gain["conventional + geometric wave"] > 9 and rank <= 0.05 else "GEOMETRY ADDS NO INFORMATION")
    if mass:
        l = line(sum(load(Path(folder) / f"mass/{i}.npz")["all_os"] for i in new).astype(float))
        out["P5"] = l | dict(result="LINE PRESENT" if l["z"] >= 5 else "NO LINE")
    if paper:
        u = unfolded.run(paper)
        ok = [((HISTORICAL - f["locked"][0]) / f["locked_error"][0], f["locked"][0] / f["locked_error"][0], f["locked"][0]) for f in u["fits"]]
        out["P6"] = u | dict(result="WAVE SUPPORTED" if all(b >= 5 and e >= HISTORICAL / 2 for _, b, e in ok) else "HISTORICAL SIZE EXCLUDED" if all(a >= 3 for a, _, _ in ok) else "INCONCLUSIVE")
    return out


if __name__ == "__main__":
    if sys.argv[1] == "choose":
        d = choose(json.loads(Path(sys.argv[2]).read_text()))
        (AUDIT / "protocol_b_files.json").write_text(json.dumps(d, indent=1) + "\n"); print(json.dumps(d, indent=1))
    elif sys.argv[1] == "rehearse":
        r = evaluate(("H2", "G2"), ("H1", "G1"), mass=True, folder=AUDIT / "histograms")
        Path(sys.argv[2]).write_text(json.dumps(r, indent=1) + "\n"); print(json.dumps(r, indent=1))
    else:
        files = json.loads((AUDIT / "protocol_b_files.json").read_text())
        labels = [f"{p}{i:02d}" for p in files for i in range(len(files[p]))]
        r = evaluate(labels, DEV, first=True, mass=True, paper=sys.argv[3], folder=sys.argv[2])
        Path(sys.argv[4]).write_text(json.dumps(r, indent=1) + "\n"); print(json.dumps(r, indent=1))
