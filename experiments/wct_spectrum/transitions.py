"""Quantum numbers, photon coupling and admissible observable maps of the collective modes.   python transitions.py   (seconds)

No recorded frequency is used here. Input: audit/.../theory/{tube_*,loops,ladder}.json. Output: predictions.json."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.special import loggamma

import collective_operator as co

OUT = Path(__file__).resolve().parents[2] / "audit/2026-12-26-spectrum/theory"
load = lambda f: json.loads((OUT / f"{f}.json").read_text())
k_of = lambda r: 2 * np.pi / abs(np.log(r))
MODES = {f"out{p}": (p, -1) for p in range(2, 7)} | {f"in{p}": (p, 1) for p in range(2, 7)} | {f"st{p}": (p, 1) for p in range(0, 5)}


def quantum(*modes):
    """All (|K|, parity) of a state with these quanta. K = sum of +-p; parity = (reflection in the ring plane) * (-1)^K."""
    Ks, z = {0}, 1
    for m in modes:
        p, s = MODES[m]
        Ks, z = {k + g * p for k in Ks for g in (1, -1)}, z * s
    return sorted({(abs(k), z * (-1) ** (k % 2)) for k in Ks})


def one_photon(*modes):
    """A muon pair from one photon is 1--. Needs J = 1 >= |K| and negative parity; both signs of C exist, from windings n and -n."""
    return any(K <= 1 and P == -1 for K, P in quantum(*modes))


def multipole(m):
    """Photon that takes the one-quantum band head J = p to the ground state J = 0+: order p, electric if P = (-1)^p."""
    (K, P), = quantum(m)
    return None if K == 0 else ("E" if P == (-1) ** K else "M") + str(K)


def edge(x, L): return np.where(x < 1, np.clip(1 - x * x, 0, None) ** (L + .5), 0.)   # pairs per d ln m from a transition of order L


def response(k, L):
    """|Fourier integral| of the derivative of `edge` in ln m: how much of a sharp step is left at log-frequency k."""
    a, s = 1j * k / 2, L + .5
    return float(np.exp((loggamma(1 + a) + loggamma(s + 1) - loggamma(s + 1 + a)).real))


def families(case):
    """Frequencies of a neutral ring in the limit of many turns, in units of (B/2 S tau)^(1/2)/R^2."""
    c = load(f"tube_{case}")
    X = c["mu"] * c["q"] ** 2 / c["S"]
    out = {f"out{p}": (p * p * (p * p - 1.)) ** .5 for p in range(2, 7)}
    out |= {f"in{p}": (p * p - 1) / (1 + X / p ** 2) ** .5 for p in range(2, 7)}
    return X, out


def main():
    loops = load("loops")
    out = dict(alpha={}, inertia={}, limits={})
    for c in "abc":
        t = load(f"tube_{c}")
        X, f = families(c)
        out["alpha"][c], out["inertia"][c] = t["alpha"], (1 + X) / 2
        out["limits"][c] = {f"{b}/{a}": dict(ratio=f[b] / f[a], k=k_of(f[b] / f[a])) for a, b in (("out2", "out3"), ("out3", "out4"), ("out4", "out5"), ("in2", "in3"), ("in2", "out2"), ("in3", "out3"))}
    out["isotropic"] = {"in3/in2": 8 ** .5, "k": k_of(8 ** .5), "in2/out2": .6 ** .5, "in3/out3": .8 ** .5}
    out["states"] = {m: dict(KP=quantum(m), one_photon=one_photon(m), transition=multipole(m)) for m in MODES}
    pairs = [m for m in combinations([m for m in MODES if m[-1] in "234"], 2) if one_photon(*m)]
    out["two_quanta_one_photon"] = ["+".join(m) for m in pairs]
    out["field"] = {str(x): dict(ratio=(((72 + x * loops["field"]["3"]) / (12 + x * loops["field"]["2"])) ** .5)) for x in (0, .01, .1, 1., 10., 1e9)}
    for v in out["field"].values():
        v["k"] = k_of(v["ratio"])
    fam = load("ladder")["family"]
    ok = [r for r in fam if min(r["amplitude"] + r["phase"]) > -1e-4]
    out["ball"] = dict(stable_norms=[r["M"] for r in ok], gap=[min(r["m0sq"] for r in ok), max(r["m0sq"] for r in ok)], ladder_k=[min(r["ladder_k"] for r in ok), max(r["ladder_k"] for r in ok)],
                       largest_mode_ratio=max((r["threshold"] / min(x for x in r["amplitude"][1:] + r["phase"][1:] if x > 1e-4)) ** .5 for r in ok if min(r["amplitude"][2:]) > .01))
    ks = {"out3/out2": k_of(6 ** .5)}
    out["edge_response"] = {name: {L: response(k, L) for L in (1, 2, 3, 4)} for name, k in ks.items()}
    W = np.log(60.)
    out["largest_wave_from_edges"] = {name: 2 * response(k, 2) / (W * k) for name, k in ks.items()}
    OUT.joinpath("predictions.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, default=float))
