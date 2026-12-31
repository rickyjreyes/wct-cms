"""Receipts, kept apart for mathematical, numerical and empirical results. Reads stored outputs only."""
import hashlib
import json
import sys
from pathlib import Path

import finite_size
import kinetic_metrics
import photon_transitions
import vacuum_kernel

ROOT = Path(__file__).resolve().parents[2]
A = ROOT / "audit/2026-12-31-observable"


def load(f):
    return json.loads((A / f).read_text())


def main(out):
    lean = (A / "lean_check.txt").read_text()
    rest = {f.stem: json.loads(f.read_text()) for f in sorted(A.glob("theory/ring_rest_*.json"))}
    ring = {f.stem: json.loads(f.read_text()) for f in sorted(A.glob("theory/healthy_ring_*.json"))}
    modes = {f.stem: json.loads(f.read_text()) for f in sorted(A.glob("theory/healthy_modes_*.json"))}
    f1, f2 = load("empirical/momentum_f1.json"), load("empirical/pair_limits_f2.json")
    s = load("statistics/summary.json")
    sf = load("theory/self_field.json")["coefficients"]
    r = dict(
        date="2026-12-31",
        mathematical=dict(
            symbolic_kinetic={k: str(v) for k, v in kinetic_metrics.symbolic().items()}, symbolic_medium={k: str(v) for k, v in vacuum_kernel.medium().items()},
            lean=dict(version="4.23.0", errors=lean.count("error"), sorry="sorry" in lean, theorems=lean.count("depends on axioms"), axioms="propext, Classical.choice, Quot.sound"),
            width_ratio=str(photon_transitions.width_ratio()), not_proved=["closed form of G_p (self_field.py): identified from numbers for p = 1 to 5", "C/n^2 coefficients: computed"]),
        numerical=dict(
            inertia_over_energy_minus_1={k: [v["inertia_axis"] - 1, v["inertia_plane"] - 1] for k, v in rest.items()},
            control_field_levels={k: [m["ratio"] for m in v["modes"] if m["ratio"]] for k, v in rest.items()},
            healthy_ring_bending_energy={k: v["excess"] / v["predicted"] for k, v in ring.items()}, healthy_ring_gradient_check={k: v["gradient_check"] for k, v in ring.items()},
            healthy_modes={k: dict(force=v["force"], lowest=min(min(x["omega2"]) for x in v["rows"]), gauge_leak=max(x["gauge_leak"] for x in v["rows"])) for k, v in modes.items()},
            healthy_modes_note="negative values at finite grid spacing belong to the symmetry modes and vanish as the spacing squared; see extrapolated",
            extrapolated=[dict(s=x["s"], m2=x["m2"], n=x["n"], ratios=x["ratios"], zero_modes=x["zero_modes"]) for x in finite_size.extrapolate(str(A / "theory"))],
            self_field={k: dict(F=v["F"], F_direct=v["F_direct"][-1], G=v["G"], G_direct=v["G_direct"][-1]) for k, v in sf.items()},
            rates={k: [v["exact_value"], v["direct"]] for k, v in load("theory/photon_transitions.json")["rates"].items()},
            null=[dict(q=x["q"], p=x["p"], z=x["z_global"]) for x in s["null"]["rows"]], coverage=[dict(E=x["E"], lumi=x["lumi"], in68=x["in68"], in95=x["in95"]) for x in s["coverage"]]),
        empirical=dict(
            F1=dict(blind=False, data=f1["files"], pairs=f1["pairs"], kappa_minus_1={k: [v["kappa_minus_1"], v["error"]] for k, v in f1["resonances"].items()},
                    rule="|kappa - 1| + 5 sd < 0.01 for all three", mechanism_rejected=all(abs(v["kappa_minus_1"]) + 5 * v["error"] < .01 for v in f1["resonances"].values()), expected="yes, from Lorentz invariance"),
            F2=dict(blind=False, limits_pairs=[min(x["limit_pairs"] for x in f2["rows"]), max(x["limit_pairs"] for x in f2["rows"])], significance=None, note=f2["note"]),
            F3="not run: no eligible data", significance_of_any_prediction=None, reserved_files_opened=0, earlier_failures="unchanged: sqrt(6) map failed all four criteria of Protocol E"),
        files={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for d in (A / "theory", A / "statistics", A / "empirical") for p in sorted(d.glob("*.json"))})
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    r = main(sys.argv[1])
    print(json.dumps({k: v for k, v in r.items() if k != "files"}, indent=1)[:2600])
