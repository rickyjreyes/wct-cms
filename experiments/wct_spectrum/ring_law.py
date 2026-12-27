"""The finite-winding law against the full second variation of every stored ring, and the rest-energy identity.   python ring_law.py

Law: ln[w_p/w_q / sqrt(p^2(p^2-1)/(q^2(q^2-1)))] = alpha (p^2-q^2)/(2 R^2) + O(R^-4), alpha from the straight tube, nothing fitted.
Consequence without any coefficient: the shortfalls of w4/w3 and w3/w2 stand as 7 : 5, those of w5/w4 and w3/w2 as 9 : 5.
Rest energy of a neutral ring: E0 = F + m0^2 M = 2 pi n I, I the circulating current."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT, OLD = ROOT / "audit/2026-12-26-spectrum/theory", ROOT / "audit/2026-12-26-closure/theory"


def main():
    rows = []
    for f in ("rings_a1", "rings_a2", "rings_b", "rings_c"):
        for r in json.loads((OLD / f"{f}.json").read_text()):
            t = json.loads((OUT / f"tube_{r['case']}.json").read_text())
            p = np.arange(2, 6)
            y = np.diff(np.log(np.array(r["out"]) / (p * p * (p * p - 1.)))) / 2          # log shortfall of w3/w2, w4/w3, w5/w4
            x = t["alpha"] * np.array([5, 7, 9]) / 2 / r["R"] ** 2
            rows.append(dict(case=r["case"], n=r["n"], R=r["R"], shortfall=y.tolist(), predicted=x.tolist(), ratio32=6 ** .5 * np.exp(y[0]), ratio32_predicted=6 ** .5 * (1 + x[0]),
                             ratio43=(10 / 3) ** .5 * np.exp(y[1]), seven_fifths=y[1] / y[0], nine_fifths=y[2] / y[0], E0=r["E"] - r["nu"] * r["M"], E0_from_current=2 * np.pi * r["n"] * t["current"]))
    return rows


if __name__ == "__main__":
    rows = main()
    (OUT / "ring_law.json").write_text(json.dumps(rows, indent=1) + "\n")
    for r in rows:
        print(r["case"], r["n"], *(f"{k} {np.round(r[k], 4)}" for k in ("shortfall", "predicted", "ratio32", "ratio32_predicted", "seven_fifths", "nine_fifths", "E0", "E0_from_current")))
