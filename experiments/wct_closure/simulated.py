"""Does the historical residual appear in a simulation that never saw the measured momentum or angular spectra?

Input: official CMS simulation of muon-enriched QCD (eight ranges of the hard scale, 2016 post-VFP, NanoAODv9) and Drell-Yan, reduced by
extract.py exactly like the data. Only two things come from data: how strongly each trigger was prescaled (one number per trigger, from a
region of high momentum) and overall yields. No momentum, angle or mass spectrum is adjusted.

python simulated.py reduce SIM_FOLDER DATA_FOLDER DY_FOLDER     histograms with weights; prints statistics only, no residual is computed
python simulated.py evaluate CHANNEL                            the frozen test, one channel (ss, os_non, os), about a minute
python simulated.py combine                                     corrected probabilities and verdicts
"""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "experiments/wct_geometry"))

from collective import pipeline  # noqa: E402
from events import Muons  # noqa: E402
from spectra import residual  # noqa: E402

OUT = ROOT / "audit/2026-12-26-closure/simulation"
EDGES = np.geomspace(2, 120, 351)
CENTERS = np.sqrt(EDGES[1:] * EDGES[:-1])
# Published cross sections in pb after the muon filter (records of the matching MiniAOD samples)
QCD = {"015": 2.803e6, "020": 2.529e6, "030": 1.367e6, "050": 3.778e5, "080": 8.897e4, "120": 2.118e4, "170": 7.011e3, "300": 6.203e2}
CHANNELS = ("ss", "os_non", "os")
REFERENCE = "HLT_Mu30_TkMu11"
TOYS = 3000


def reference(M):
    """Events with two muons well above the thresholds that fired an unprescaled path without isolation, not both isolated"""
    two = M.n == 2
    i = M.first[two]
    hi, lo = np.maximum(M.pt[i], M.pt[i + 1]), np.minimum(M.pt[i], M.pt[i + 1])
    out = np.zeros(len(M.n), bool)
    out[np.flatnonzero(two)] = (hi > 33) & (lo > 13) & (np.maximum(M.iso[i], M.iso[i + 1]) > .25) & (M.q[i] * M.q[i + 1] < 0)
    return out & M.bits(REFERENCE)


def fired(M):
    return ((M.trigger[:, None] >> np.arange(len(M.meta["triggers"]), dtype=np.uint64)) & np.uint64(1)).astype(bool)


def spectra(M, w):
    """Weighted mass histograms and their squared weights, historical selection"""
    i, j = M.pairs()
    m, sign, u = M.pair_mass(i, j).astype(float), M.q[i] * M.q[j], w[M.owner[i]]
    non = np.maximum(M.iso[i], M.iso[j]) >= .15
    out = {}
    for c, ok in (("ss", sign > 0), ("os_non", (sign < 0) & non), ("os", sign < 0)):
        out[c] = np.histogram(m[ok], EDGES, weights=u[ok])[0]
        out[c + "_2"] = np.histogram(m[ok], EDGES, weights=u[ok] ** 2)[0]
    return out


def reduce(sim, data, dy):
    D = [Muons(f) for f in sorted(glob.glob(f"{data}/*_full.npz"))]
    names = D[0].meta["triggers"]
    a = np.array([[fired(M)[reference(M)].sum(0), np.full(len(names), reference(M).sum())] for M in D]).sum(0)
    files = {k: sorted(glob.glob(f"{sim}/Q{k}_*.npz")) for k in QCD}
    seen = {k: sum(json.loads(str(np.load(f)["meta"]))["certified"] for f in v) for k, v in files.items()}
    b = np.zeros((2, len(names)))
    for k, v in files.items():
        for f in v:
            M = Muons(f)
            r = reference(M)
            b += QCD[k] / seen[k] * np.array([fired(M)[r].sum(0), np.full(len(names), r.sum())])
    p = np.where(b[0] > 0, (a[0] / a[1]) / np.maximum(b[0] / b[1], 1e-9), 0).clip(0, 1)
    p[(p > .7)] = 1                                                    # unprescaled; the rest is composition and simulation error
    H = {c + s: np.zeros(350) for c in CHANNELS for s in ("", "_2")}
    for k, v in files.items():
        for f in v:
            M = Muons(f)
            w = QCD[k] / seen[k] * (1 - np.prod(np.where(fired(M), 1 - p, 1.), 1))
            for c, h in spectra(M, w).items():
                H[c] += h
    Z = {}
    for x in ("dy10", "dy50"):
        M = Muons(f"{dy}/{x}.npz")
        Z[x] = spectra(M, 1 - np.prod(np.where(fired(M), 1 - p, 1.), 1))
        Z[x]["events"] = M.meta["certified"]
    T = {c: np.array([spectra(M, np.ones(len(M.n)))[c] for M in D]) for c in CHANNELS}
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / "histograms.npz", **{f"qcd_{k}": v for k, v in H.items()}, **{f"{x}_{c}": Z[x][c] for x in Z for c in ("os", "os_2")}, **{f"data_{c}": v for c, v in T.items()})
    meta = dict(prescale=dict(zip(names, p.round(5).tolist())), reference_events=dict(data=int(a[1][0]), simulation_weighted=float(b[1][0])), generated=seen, cross_section_pb=QCD,
                dy_events={x: Z[x]["events"] for x in Z}, data_files=[Path(f).name for f in sorted(glob.glob(f"{data}/*_full.npz"))],
                effective={c: float(H[c].sum() ** 2 / H[c + "_2"].sum()) for c in CHANNELS}, simulated_pairs_per_pb={c: float(H[c].sum()) for c in CHANNELS}, data_pairs={c: int(T[c].sum()) for c in CHANNELS})
    (OUT / "inputs.json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps({k: meta[k] for k in ("effective", "simulated_pairs_per_pb", "data_pairs", "reference_events")}, indent=1))


def vector(h):
    r = pipeline(h)[0]
    return np.array([r["locked"], r["quadrature"]])


def cocktail(z):
    """All opposite-sign pairs: QCD scaled to the same-sign yield of data, Drell-Yan scaled to the Z window. Two numbers."""
    d, s = z["data_os"].sum(0), z["data_ss"].sum() / z["qcd_ss"].sum()
    dy = z["dy10_os"] * DY10 + z["dy50_os"]
    dy2 = z["dy10_os_2"] * DY10 ** 2 + z["dy50_os_2"]
    peak = (CENTERS > 80) & (CENTERS < 100)
    t = (d[peak].sum() - s * z["qcd_os"][peak].sum()) / dy[peak].sum()
    return s * z["qcd_os"] + t * dy, s * s * z["qcd_os_2"] + t * t * dy2


DY10 = None                                                            # relative luminosity of the two Drell-Yan samples, set in evaluate


def evaluate(c):
    global DY10
    z, meta = dict(np.load(OUT / "histograms.npz")), json.loads((OUT / "inputs.json").read_text())
    DY10 = (18610. / meta["dy_events"]["dy10"]) / (6077.22 / meta["dy_events"]["dy50"])          # cross sections in pb
    rng = np.random.default_rng([20261226, CHANNELS.index(c)])
    h, v = (z[f"qcd_{c}"], z[f"qcd_{c}_2"]) if c != "os" else cocktail(z)
    n = h.sum() ** 2 / v.sum()
    H = h * n / h.sum()
    data = np.median([vector(x) for x in z[f"data_{c}"]], 0)
    pooled = z[f"data_{c}"].sum(0) / z[f"data_{c}"].sum() * n
    u = data / np.hypot(*data)
    B = residual(CENTERS, H)[2]                                    # smooth curve through the simulation: the no-wave case
    a = vector(H)
    null = np.array([vector(rng.poisson(np.maximum(B, 0)).astype(float)) for _ in range(TOYS)])
    same = np.array([vector(rng.poisson(pooled).astype(float)) for _ in range(TOYS)])
    C = np.cov(same.T)
    far = lambda x: np.einsum("...i,ij,...j", x - same.mean(0), np.linalg.inv(C), x - same.mean(0))
    out = dict(effective_pairs=float(n), simulation=a.tolist(), data=data.tolist(), data_thinned_mean=same.mean(0).tolist(), along_data=float(a @ u), size=float(np.hypot(*a)), data_size=float(np.hypot(*data)),
               null_mean=float((null @ u).mean()), null_sd=float((null @ u).std()), p_no_wave=float((1 + (null @ u >= a @ u).sum()) / (1 + TOYS)),
                  p_same_as_data=float((1 + (far(same) >= far(a)).sum()) / (1 + TOYS)), power=float(np.mean(same @ u > np.quantile(null @ u, 1 - .01 / 3))))
    (OUT / f"{c}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(c, json.dumps(out), flush=True)


def combine():
    out = {c: json.loads((OUT / f"{c}.json").read_text()) for c in CHANNELS}
    order = sorted(CHANNELS, key=lambda c: out[c]["p_no_wave"])
    worst = 0.
    for k, c in enumerate(order):
        worst = max(worst, min(1., (len(CHANNELS) - k) * out[c]["p_no_wave"]))
        out[c]["holm"] = worst
        out[c]["appears"], out[c]["size_agrees"] = bool(worst < .01), bool(out[c]["p_same_as_data"] > .05)
    (OUT / "result.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    dict(reduce=reduce, evaluate=evaluate, combine=combine)[sys.argv[1]](*sys.argv[2:])
