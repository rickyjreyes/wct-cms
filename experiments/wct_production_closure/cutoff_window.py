"""What stays calculable below the cutoff, and what that does to the threshold for ring pairs.

E_U is the energy where a tree partial wave of the massless four-field scattering reaches 1/2. The pair rate of sigma is a prediction only for pair masses between
2 m and E_U. Demand E_U >= k m. Then
  proved   (Theorem 2):   2 M_n >= n E_U >= k n m
  sampled  (71 couplings): least M_n/(n m) with k m, sqrt2 g F and q g F all below E_U, g as large as that allows
k = 1 is the frozen scan (reported minimum 3.55); it admits couplings where the sigma pair threshold 2 m lies above the cutoff.
Also: how the sampled minimum moves with the convention for the cutoff (wave at 1/4, 1/2, 1), since M_n/(n m) goes like 1/g^2.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from production_checks import quadratic, wave

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"
CH = ((0, 0), (1, 1), (2, 0), (0, 2), (2, 2))
_K = {}


def reach(c, level=.5):
    """Smallest E/F at which any wave reaches the level; closed form, each wave is a s + b c s^2."""
    if not _K:
        for ch in CH:
            a = quadratic(lambda s: wave(s, 0., *ch))[1]
            _K[ch] = (a, quadratic(lambda s: wave(s, 1., *ch))[0])
    best = np.inf
    for a, b in _K.values():
        for sign in (1, -1):
            for r in np.roots([b * c, a, -sign * level]) if abs(b * c) > 1e-14 else ([sign * level / a] if a else []):
                if abs(np.imag(r)) < 1e-12 and np.real(r) > 0:
                    best = min(best, float(np.real(r)) ** .5)
    return best


def least(x, k, level=.5):
    top = max(k * x["m2"] ** .5, 2 ** .5, x["q"])
    f = lambda g: top * g - reach(x["s"] / g ** 2, level)
    gs = np.geomspace(1e-4, 60, 240)
    v = np.array([f(g) for g in gs])
    i = int(np.argmax(v > 0))
    g = brentq(f, gs[i - 1], gs[i])
    e = reach(x["s"] / g ** 2, level)
    return dict(s=x["s"], m2=x["m2"], g=g, cutoff_over_m=e / (x["m2"] ** .5 * g), mass_over_quantum=x["K0"] / (x["m2"] ** .5 * g * g), pair_over_cutoff=2 * x["K0"] / (g * e), loop=(top * g / (4 * np.pi * 2 ** .5)) ** 2)


def main(out):
    P = [x for f in sorted((A / "theory").glob("region_*.json")) for x in json.loads(f.read_text()) if x["B"] > 0]
    share = json.loads((A / "production/independent.json").read_text())["window"]["13 TeV, m = 510"]
    rows = []
    for k in (1., 2., 2.5, 3., 4., 5., 6.):
        b = min((least(x, k) for x in P), key=lambda r: r["mass_over_quantum"])
        rows.append(dict(k=k, sampled=b["mass_over_quantum"], at={c: b[c] for c in ("s", "m2", "g", "cutoff_over_m", "loop")}, proved_pair_threshold_over_nm=k, sampled_pair_threshold_over_nm=2 * b["mass_over_quantum"],
                         rate_below_cutoff=share.get(f"{k:g}" if k % 1 else f"{k:.1f}", 0.)))
    conv = {str(v): min(least(x, 1., v)["mass_over_quantum"] for x in P) for v in (.25, .5, 1.)}
    near = sorted((least(x, 1.) for x in P), key=lambda r: r["mass_over_quantum"])[:8]
    r = dict(points=len(P), rows=rows, convention=conv, lowest=[{c: v[c] for c in ("s", "m2", "g", "mass_over_quantum")} for v in near])
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1])
    for v in r["rows"]:
        print({k: (round(q, 3) if isinstance(q, float) else q) for k, q in v.items()})
    print(r["convention"], *r["lowest"], sep="\n")
