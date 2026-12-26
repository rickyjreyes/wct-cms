"""Comparison of the frozen predictions with the recorded CMS numbers, by the rules of Protocol E.   python compare.py   (seconds)
Reads only results that are already in the repository. No event file is opened and no residual is recomputed."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "audit/2026-12-26-spectrum"
K0, SIZE = 7.025825825825827, .123                                     # recorded frequency; historical size of the wave
WINDOW = np.log(120 / 2)


def main():
    p = json.loads((OUT / "theory/predictions.json").read_text())
    tubes = {c: json.loads((OUT / f"theory/tube_{c}.json").read_text()) for c in "abc"}
    sim = json.loads((ROOT / "audit/2026-12-26-closure/simulation/result.json").read_text())
    ks = {}
    for c in "abc":
        for f, v in p["limits"][c].items():
            ks[f if f.startswith("out") and f[5:].startswith("out") else f"{f} ({c})"] = v["k"]
    ks["in3/in2 (isotropic inertia)"] = p["isotropic"]["k"]
    rel = {f: k / K0 - 1 for f, k in ks.items()}
    best = min(rel, key=lambda f: abs(rel[f]))
    lo, hi = min(ks.values()), max(ks.values())
    chance = 1 - (1 - 2 * abs(rel[best]) / np.log(hi / lo)) ** len(ks)
    need = 2 * np.pi / K0 - np.log(6) / 2                              # change of ln(w3/w2) that would give the recorded number
    turns = {c: dict(R=(2.5 * t["alpha"] / need) ** .5, n=t["q"] * (2.5 * t["alpha"] / need) ** .5) for c, t in tubes.items()}
    positions = [.5 * np.log(q * q * (q * q - 1) / 12) for q in range(2, 7)]
    wave = p["largest_wave_from_edges"]["out3/out2"]
    r = dict(
        E1_frequency=dict(closest=best, k=ks[best], relative=rel[best], families=len(ks), chance_of_one_this_close=chance, independent_value_of_turns=False, turns_that_would_give_it=turns, passed=False),
        E2_charge=dict(predicted_same_sign=0., measured_same_sign=sim["ss"]["data_size"], spread=sim["ss"]["null_sd"], sigma=sim["ss"]["data_size"] / sim["ss"]["null_sd"], passed=bool(sim["ss"]["data_size"] < 3 * sim["ss"]["null_sd"])),
        E3_size=dict(largest_possible=wave, measured=sim["os"]["data_size"], passed=bool(wave >= sim["os"]["data_size"])),
        E4_regularity=dict(predicted_spacings=np.diff(positions).tolist(), recorded_spacing=2 * np.pi / K0, periods_in_window=WINDOW * K0 / 2 / np.pi, passed=bool(np.ptp(np.diff(positions)) < .1 * 2 * np.pi / K0)))
    r["map_explains_recurrence"] = all(v["passed"] for v in r.values())
    (OUT / "comparison.json").write_text(json.dumps(r, indent=1, default=float) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, default=float))
