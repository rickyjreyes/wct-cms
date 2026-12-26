"""From ring modes to what a muon-pair spectrum could show: exponents, selection rules, inertia, mass ratios.
python observable.py     reads the stored results of ring_study.py and writes observable.json (one second)"""
import itertools
import json

import numpy as np

from ring_study import OUT

SQ6 = 6 ** .5


def load(n): return json.loads((OUT / f"{n}.json").read_text())


def k_of(ratio): return 2 * np.pi / np.log(ratio)


def all_rings(): return [r for f in ("rings_a1", "rings_a2", "rings_b", "rings_c") for r in load(f)]


def law(T, r):
    """Reduced theory against the full second variation. No number is adjusted."""
    t, R = T[r["case"]], r["R"]
    p, I = np.arange(2, 6), t["q"] ** 2 * t["mu"]
    B = np.array(r["out"]) * 2 * t["S"] * R ** 4 / (p ** 2 * (p ** 2 - 1.))
    s = np.arange(6)
    return dict(case=r["case"], n=r["n"], R=R, r32=(r["out"][1] / r["out"][0]) ** .5, r43=(r["out"][2] / r["out"][1]) ** .5, bending=B.tolist(),
                stretching_over_theory=(np.array(r["stretch"]) / (t["K"] / 2 / R ** 2 * (1 / t["S"] + s ** 2 / I))).tolist())


def limit(rows, case, key):
    """Value at infinite radius from the two largest rings, error 1/R^2."""
    a, b = sorted((r for r in rows if r["case"] == case), key=lambda r: r["R"])[-2:]
    return (b[key] * b["R"] ** 2 - a[key] * a["R"] ** 2) / (b["R"] ** 2 - a["R"] ** 2)


def allowed(r, top=8):
    """Lowest states of a ring that can have spin 1 and couple to a current along (odd, K = 0) or across (even, |K| = 1) the axis.
    A quantum of mode p carries K = +p or -p. Up to three quanta of the modes stored."""
    w = [(x ** .5, p, 1, f"out {p}") for p, x in enumerate(r["out"], 2)] + [(x ** .5, p, 0, f"in {p}") for p, x in enumerate(r["bend"], 2) if x > 0]
    w += [(x ** .5, p, 0, f"stretch {p}") for p, x in enumerate(r["stretch"])]
    seen = {}
    for c in (1, 2, 3):
        for m in itertools.combinations_with_replacement(w, c):
            odd = sum(x[2] for x in m) % 2
            K = {abs(sum(s * x[1] for s, x in zip(sg, m))) for sg in itertools.product((1, -1), repeat=c)}
            if (odd and 0 in K) or (not odd and 1 in K):
                seen[" + ".join(x[3] for x in m)] = sum(x[0] for x in m)
    return [dict(state=k, w=float(v)) for k, v in sorted(seen.items(), key=lambda t: t[1])[:top]]


def main():
    T = {t["case"]: t for t in load("tubes")}
    rows = [law(T, r) for r in all_rings()]
    out = dict(rings=rows, limits={c: dict(r32=limit(rows, c, "r32"), r43=limit(rows, c, "r43"), sqrt6=SQ6, sqrt10_3=(10 / 3) ** .5) for c in "abc"})
    out["bending_limit"] = {}
    for c in "abc":
        a, b = sorted((r for r in rows if r["case"] == c), key=lambda r: r["R"])[-2:]
        out["bending_limit"][c] = (b["bending"][0] * b["R"] ** 2 - a["bending"][0] * a["R"] ** 2) / (b["R"] ** 2 - a["R"] ** 2)
    out["inertia_across_over_along"] = {c: .5 * (1 + t["q"] ** 2 * t["mu"] / t["S"]) for c, t in T.items()}
    out["current"] = []
    for n in (20, 40):
        c = load(f"current_{n}")
        for r in c["rows"]:
            a, b = (sorted(map(abs, r[x])) for x in ("l2", "l3"))
            out["current"].append(dict(n=n, G=r["G"], slow=b[0] / a[0], fast=b[1] / a[1], product=(b[0] * b[1] / a[0] / a[1]) ** .5, k_slow=k_of(b[0] / a[0]), k_fast=k_of(b[1] / a[1])))
    out["frequency_range"] = dict(ratio=[1.5, 4.], k=[k_of(4.), k_of(1.5)], neutral_rings={f"{r['case']}{r['n']}": k_of(r["r32"]) for r in rows}, limit=k_of(SQ6))
    r = next(r for r in load("rings_a1") if r["n"] == 20)
    E0 = r["E"] - r["nu"] * r["M"]
    w2, w3 = (x ** .5 for x in r["out"][:2])
    out["neutral_n20"] = dict(rest_energy=E0, w2=w2, w3=w3, action=E0 / w2, mass_ratio={str(h): (E0 + h * w3) / (E0 + h * w2) for h in (1., 100., E0 / w2)}, threshold=(-r["nu"] - .2) ** .5, allowed=allowed(r))
    d = load("neutral")
    out["neutral_window"] = dict(rows=[dict(turn=x["turn"], m0_squared=-x["nu"], lowest=min([x["stretch"][0]] + x["out"] + x["bend"])) for x in d["rings"]], vacuum_is_lowest_above=-d["bulk"]["e"], vacuum_is_stable_above=-d["bulk"]["spread"])
    (OUT / "observable.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    return out


if __name__ == "__main__":
    o = main()
    print(json.dumps({k: v for k, v in o.items() if k not in ("rings",)}, indent=1, default=float))
