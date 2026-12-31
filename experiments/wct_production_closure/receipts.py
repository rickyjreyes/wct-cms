"""Receipts of the production and electromagnetic closure study: verdicts of every frozen test, checks, hashes. Reads stored outputs only."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

import energy_bound
import loop_field

ROOT = Path(__file__).resolve().parents[2]
A = ROOT / "audit/2026-12-31-production"


def load(f):
    return json.loads((A / f).read_text())


def stability():
    d = {f.stem: json.loads(f.read_text()) for f in sorted((A / "stability").glob("*.json"))}
    r = dict(sectors={}, lumps={}, evolution={}, rings={})
    for k, v in d.items():
        if k.startswith("tail"):
            r["sectors"][k] = v["p0"]
        elif v.get("case") in ("lump", "ring"):
            r["lumps"][k] = {a: v[a] for a in ("case", "n", "h", "s", "m2", "E", "per_turn", "degree")}
        elif v.get("case") in ("mode", "kick"):
            r["evolution"][k] = {a: v.get(a) for a in ("n", "h", "options", "rest", "energy_change", "energy_change_max", "degree", "gap", "omega", "misfit")}
        elif "per_turn" in v:
            r["rings"][v["n"]] = v["E"]
    return r


def main(out):
    lean = (A / "lean_check.txt").read_text()
    G1 = load("verdicts/G1_G2.json")
    am = load("verdicts/amended.json")
    st = stability()
    r = dict(
        date="2026-12-31",
        frozen_run=dict(G1={k: v["passed"] for k, v in G1["G1"].items()}, G2={k: {a: b["passed"] for a, b in v.items()} for k, v in G1["G2"].items()}, note="failed at the frozen mesh; kept"),
        amended_run={g: {k: dict(extrapolated=v["extrapolated"], passed=v["passed"], change_passed=v.get("change_passed")) for k, v in am[g].items()} for g in ("G1", "G1b", "G2", "G3", "G4")},
        stability=st, stability_verdicts=load("verdicts/stability.json"),
        mathematical=dict(form_identity=str(energy_bound.degree_identity()), squares=[str(v) for v in energy_bound.squares()], lean=dict(version="4.23.0", theorems=lean.count("depends on axioms"), errors=lean.count("error"), sorry="sorry" in lean),
                          rules={k: [str(c) for c in v] for k, v in loop_field.levels(6)[1].items()}),
        production=dict(unitarity=load("theory/vertices.json")["reach"], least_mass_over_quantum=min(x["mass_over_quantum"] for f in (A / "theory").glob("region_*.json") for x in json.loads(f.read_text())),
                        least_pair_over_cutoff=min(x["pair_over_cutoff"] for f in (A / "theory").glob("region_*.json") for x in json.loads(f.read_text())),
                        reach={x["machine"]: {k: v for k, v in x.items() if isinstance(v, dict)} for x in load("production/sensitivity.json")["reach"]}),
        empirical=dict(datasets_opened=0, reserved_files_opened=0, published_limits=["arXiv:2410.09164", "hep-ex/0305031"], significance_claimed=None),
        files={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(A.rglob("*")) if p.is_file() and p.name != "receipts.json" and p.suffix != ".png"})
    Path(out).write_text(json.dumps(r, indent=1, default=lambda v: v.item() if isinstance(v, np.generic) else str(v)) + "\n")
    return r


if __name__ == "__main__":
    r = main(sys.argv[1])
    print(json.dumps({k: r[k] for k in ("frozen_run", "amended_run", "stability_verdicts", "stability")}, indent=1)[:6000])
