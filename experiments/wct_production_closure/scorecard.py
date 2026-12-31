"""Scorecard of Protocol G from the stored verdicts: frozen, amended, refined and holdout scores side by side, never merged.

python scorecard.py reports/06_scorecard.md
"""
import json
import sys
from pathlib import Path

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"


def load(f):
    return json.loads((A / f).read_text())


def count(rows, key="passed"):
    v = [q[key] for q in rows]
    return ("pass" if all(v) else "**fail**") + f", {sum(v)} of {len(v)}"


def span(rows, f="{:.3f}"):
    v = [q["extrapolated"] for q in rows]
    return "–" if any(a != a for a in v) else f"{f.format(min(v))} to {f.format(max(v))}"


def main(out):
    fro, am, re, st = load("verdicts/G1_G2.json"), load("verdicts/amended.json"), load("verdicts/refined.json"), load("verdicts/stability.json")
    first = load("verdicts/stability_frozen.json")
    g2 = [w for v in fro["G2"].values() for w in v.values()]
    charged, neutral = ([v for k, v in am["G2"].items() if k.startswith("x=0") == z] for z in (False, True))
    rc, rn = ([v for k, v in re["G2"].items() if k.startswith("x=0") == z] for z in (False, True))
    R = st["refined"]
    lumps = [w["difference"] for n, q in R["G7"].items() for w in q["compact"] if int(n) > 2 and w["difference"] is not None and w["at_rest"]]
    T = ["# 6. Scorecard of Protocol G", "",
         "Written by `scorecard.py` from the stored verdicts. Each column is scored on its own. **A pass on the right does not undo a failure further left.**", "",
         "- **Frozen:** settings and rules of [Protocol G](PROTOCOL_G.md), fixed before any run.",
         "- **Amended:** the same predictions and tolerances with a repaired solver and finer meshes, Amendments [1](PROTOCOL_G_AMENDMENT_1.md) to [3](PROTOCOL_G_AMENDMENT_3.md). Each was written after a failure and before the runs it governs.",
         "- **Refined:** rules of [Amendment 4](PROTOCOL_G_AMENDMENT_4.md). For G1 and G2 they were chosen **after** these runs had been seen, so that score is no independent evidence. For G6 the runs were new.", "",
         "| Test | Prediction | Frozen | Amended | Refined |", "|---|---|---|---|---|",
         f"| G1 | shift of level ratios with charge: solver / formula within 5% of 1 | {count(fro['G1'].values())} | {count(am['G1'].values())}; {span(am['G1'].values())} | {count(re['G1'].values())}; {span(re['G1'].values())} (retrospective) |",
         f"| G1b | shift of each level, within 5% (added by Amendment 2, not blind) | – | {count(am['G1b'].values())}; {span(am['G1b'].values())} | {count(re['G1b'].values())}; {span(re['G1b'].values())} (retrospective) |",
         f"| G2, with charge | relations between levels, misfit below 0.02 | {count(g2)} (with and without charge) | {count(charged)}; {span(charged, '{:+.4f}')} | {count(rc)}; {span(rc, '{:+.4f}')} (retrospective) |",
         f"| G2, no charge | the same | see above | {count(neutral)} (Amendment 2); {count(am['G2_amendment3'].values())} (Amendment 3: {span(am['G2_amendment3'].values(), '{:+.4f}')}) | {count(rn)}; {span(rn, '{:+.4f}')} (retrospective) |",
         f"| G3 | symmetry motions at zero, below 2% of ω²(2⁺) | **fail** (same meshes as G1) | {count(am['G3'].values())}; largest {100 * max(abs(v['relative']) for v in am['G3'].values()):.2f}% | – |",
         f"| G4 | ratios at a second coupling (m₂ = 1), within 10% | not run | {count(am['G4'].values())}; {span(am['G4'].values())} | – |",
         f"| G5 | no negative direction in any angular sector | {count(st['G5'].values())} | – | – |",
         f"| G6a | vibration in time evolution within 8% of the linear value | {count(st['G6a'].values())} | – | {count(R['G6a'].values())} (finer mesh) |",
         f"| G6b | kicked ring stays whole, ring number and energy conserved | {count(st['G6b'].values())} | – | {count(R['G6b'].values())} (finer mesh, integer ring number) |",
         "| G6c | strong disturbance | recorded, no prediction | – | – |",
         f"| G7 | compact lumps against rings, n = 1 to 6 | recorded, no prediction | – | n = 1, 2: a compact start ends in the ring itself. n = 3 to 6: every other state at rest lies above the ring, by {100 * min(lumps):.1f} to {100 * max(lumps):.1f}% |", ""]
    if "holdout" in re:
        h = re["holdout"]
        T += ["## Holdout: 17 turns at x = 2", "",
              "The only prospective test of the refined rule. Numbers were frozen before the ring was run. It checks solver, extrapolation and the 1/n² form together. It does **not** test the closed forms independently of the rings used in the fit.", "",
              "| quantity | predicted | found | difference | allowed | |", "|---|---|---|---|---|---|"]
        name = {"r+": "misfit of the 3⁺ relation, x = 2", "r-": "misfit of the 3⁻ relation, x = 2", "r+ x=0": "misfit of the 3⁺ relation, no charge", "r- x=0": "misfit of the 3⁻ relation, no charge"}
        for k, v in h.items():
            lab = name.get(k) or "shift of " + k[6:].replace("+", "⁺").replace("-", "⁻") + " / formula"
            T.append(f"| {lab} | {v['predicted']:.4f} | {v['found']:.4f} | {v['difference']:+.4f} | {'0.01' if k.startswith('shift') else '0.005'} | {'pass' if v['passed'] else '**fail**'} |")
        T += ["", f"**{count(h.values()).replace('**', '')}.**", ""]
    was = first["G5"]
    T += ["## Failures kept", "",
          "| What failed | Where it is stored | Cause, found afterwards |", "|---|---|---|",
          "| Frozen solver with charge | `charged/`, `charged/failed_no_axis_face/`, `verdicts/G1_G2.json` in the [audit folder](../../../audit/2026-12-31-production) | one face on the axis missing in the photon operator: shifts too large by up to 2.5 times, no convergence |",
          "| Frozen mesh h = 0.2 | the same | the mesh pins rings of 14 and 20 turns |",
          "| Extrapolation rule of Amendment 2, no charge | `verdicts/amended.json`, G2 | h = 0.2 is too coarse for 20 turns |",
          "| G1 on the amended runs | `verdicts/amended.json`, G1 | it divides by those same uncharged levels |",
          "| G6b, both kicks | `verdicts/stability.json`, G6b; `stability_frozen.json` | a lattice integral used as ring number; energy sum incomplete at the walls, time step too long |",
          "| G6b on the finer mesh, 3% kick | `verdicts/stability.json`, refined | energy drift 1.5 × 10⁻⁴: the energy sum left out the magnetic energy of the outermost cells. Lattice ring number: the two meshes got different kicks |",
          "| Prediction: no negative direction at s = 0.3, ten turns | `stability/full_n10_s.3_e.json` | mesh 0.1 is too coarse next to the boundary; none on 0.075 |",
          "| Sector count at s = 0.1 | `stability/full_n10_s.1_*.json` | mesh 0.125 hid the two-wave direction, see `boundary/low_n10_m.1.json` |",
          f"| First G5 score for 10 turns with charge | `verdicts/stability_frozen.json` ({'incomplete' if not all(v['passed'] for v in was.values()) else 'complete'} there) | sectors 129 to 192 had not been counted yet |",
          "| One turn at s = 0.3, h = 0.2 | `stability/lump1_s.3.json` | unwound through the mesh; void |", "",
          "No test was dropped. Every number above is recomputed from stored runs by the test suite."]
    Path(out).write_text("\n".join(T) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
