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


def scores(v):
    return {g: {k: q["passed"] for k, q in v[g].items() if isinstance(q, dict) and "passed" in q} for g in v if isinstance(v[g], dict) and any(isinstance(q, dict) and "passed" in q for q in v[g].values())}


def main(out):
    lean = (A / "lean_check.txt").read_text()
    G1 = load("verdicts/G1_G2.json")
    am = load("verdicts/amended.json")
    st, first, ref = load("verdicts/stability.json"), load("verdicts/stability_frozen.json"), load("verdicts/refined.json")
    window, seen, ident, second = load("production/cutoff_window.json"), load("production/applicability.json"), load("production/identification.json"), load("production/independent.json")
    r = dict(
        date="2026-12-31",
        frozen_run=dict(G1={k: v["passed"] for k, v in G1["G1"].items()}, G2={k: {a: b["passed"] for a, b in v.items()} for k, v in G1["G2"].items()}, note="failed at the frozen mesh; kept"),
        amended_run={g: {k: dict(extrapolated=v["extrapolated"], passed=v["passed"], change_passed=v.get("change_passed")) for k, v in am[g].items()} for g in ("G1", "G1b", "G2", "G3", "G4")},
        refined_run=dict(status=ref["status"], **scores({k: ref[k] for k in ("G1", "G1b", "G2")})),
        holdout_prospective={k: q["passed"] for k, q in ref["holdout"].items()},
        stability=dict(frozen=scores(st), first_scoring=scores(first), refined=scores(st["refined"]), box=st["refined"]["box"], sectors_at_other_couplings=st["sectors_at_other_couplings"], compact_against_ring={n: v["compact"] for n, v in st["refined"]["G7"].items()}, void=["stability/lump1_s.3.json (unwound through the mesh)"]),
        stiffness_boundary={str(v["m2"]): v["s0"] for v in load("theory/stiffness_boundary.json")},
        independent_checks=dict(field_coefficients=load("theory/loop_modes.json")["largest_difference"], gauge_leak_compton=second["photons"]["gauge_leak"], cutoff=max(abs(v["independent"] / v["frozen"] - 1) for v in second["unitarity"]),
                                cross_sections=max(abs(v["spinors_pb"] / v["formula_pb"] - 1) for v in second["spinors"])),
        mathematical=dict(form_identity=str(energy_bound.degree_identity()), squares=[str(v) for v in energy_bound.squares()], lean=dict(version="4.23.0", theorems=lean.count("depends on axioms"), errors=lean.count("error"), sorry="sorry" in lean),
                          rules={k: [str(c) for c in v] for k, v in loop_field.levels(6)[1].items()}),
        production=dict(unitarity=load("theory/vertices.json")["reach"], proved="2 M_n >= n E_U, hence M_n > n m / 2", sampled_only=[{k: v[k] for k in ("k", "sampled", "rate_below_cutoff")} for v in window["rows"]], limits=seen["limits"], least_mass_over_quantum=min(x["mass_over_quantum"] for f in (A / "theory").glob("region_*.json") for x in json.loads(f.read_text())),
                        least_pair_over_cutoff=min(x["pair_over_cutoff"] for f in (A / "theory").glob("region_*.json") for x in json.loads(f.read_text())),
                        reach={x["machine"]: {k: v for k, v in x.items() if isinstance(v, dict)} for x in load("production/sensitivity.json")["reach"]}),
        identification=dict(fisher_two_rings=ident["pair"], withdrawn="products of p-values (4.8 and 5.3 sigma)"),
        empirical=dict(datasets_opened=0, reserved_files_opened=0, published_limits=["arXiv:2410.09164", "hep-ex/0305031"], significance_claimed=None),
        files={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(A.rglob("*")) if p.is_file() and p.name != "receipts.json" and p.suffix != ".png"})
    Path(out).write_text(json.dumps(r, indent=1, default=lambda v: v.item() if isinstance(v, np.generic) else str(v)) + "\n")
    return r


if __name__ == "__main__":
    r = main(sys.argv[1])
    print(json.dumps({k: v for k, v in r.items() if k != "files"}, indent=1))
