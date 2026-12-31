"""Production and electromagnetic closure (experiments/wct_production_closure). Fast checks; the long runs are stored in audit/2026-12-31-production."""
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments/wct_production_closure"
A = ROOT / "audit/2026-12-31-production"
for p in (ROOT / "experiments/wct_observable_completion", HERE):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import coupled_ring  # noqa: E402
import energy_bound  # noqa: E402
import loop_field  # noqa: E402
import rates  # noqa: E402
import sectors  # noqa: E402
import sensitivity  # noqa: E402
import vertices  # noqa: E402
from coupled_ring_fixed import Repaired  # noqa: E402


def stored(f):
    return json.loads((A / f).read_text())


@pytest.fixture(scope="module")
def string():
    return coupled_ring.line(1., .1)


@pytest.fixture(scope="module")
def rings(string):
    B = string.bending()["B"]
    return {x: Repaired(string, 4, .35, coupled_ring.charge(string, B, 4, x), 4., 3.).solve() for x in (0., .1, 1.)}


def test_protocol_g_and_its_inputs_are_unchanged():
    for f, h in stored("protocol_g_hashes.json").items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f


def test_failed_frozen_runs_stay_on_record():
    v = stored("verdicts/G1_G2.json")
    assert not any(q["passed"] for q in v["G1"].values())
    for f in ("s1_m.1_n10_x1_h.2.json", "s1_m.1_n10_x3_h.2.json"):
        assert stored("charged/failed_no_axis_face/" + f)["force"] > 1


def test_level_relations():
    row, rules = loop_field.levels(5)
    assert [str(c) for c in rules["3+"]] == ["66/5", "-12"]
    assert [str(c) for c in rules["3-"]] == ["48/5", "-8"]
    for k, (a, b) in rules.items():
        for i in (0, 1):
            assert a * row["2-"][i] + b * row["2+"][i] == row[k][i]


def test_field_inertia_leaves_translations_alone():
    c = loop_field.closed()
    assert loop_field.values(c["k_in"], 1) == 0 and loop_field.values(c["G"], 1) == 0 and loop_field.values(c["F"], 1) == 0


def test_vertices_and_pair_rates():
    assert str(vertices.gauge_check()) == "0"
    assert vertices.reach(0.) == pytest.approx((16 * np.pi) ** .5, rel=1e-6)
    m = 200.
    s = 500. ** 2
    beta = (1 - 4 * m * m / s) ** .5
    want = np.pi * rates.alpha(500.) ** 2 * beta ** 3 / (3 * s) * rates.GEV2_PB
    assert float(rates.ee(500., m, photon_only=True)) == pytest.approx(want, rel=1e-9)
    # slow pairs of photons: 2 pi alpha^2 beta/s for a scalar pair
    assert float(rates.gg(2.0001 * m, m)) == pytest.approx(2 * np.pi / 137.036 ** 2 * (1 - 4 / 2.0001 ** 2) ** .5 / (2.0001 * m) ** 2 * rates.GEV2_PB, rel=2e-3)


def test_energy_floor():
    assert energy_bound.degree_identity() == 0 and energy_bound.volume_is_det() == 0
    assert all(v == 0 for v in energy_bound.squares())
    assert energy_bound.floor_shape()["second_branch_grows"]
    r = [x for f in sorted((A / "theory").glob("region_*.json")) for x in json.loads(f.read_text())]
    assert len(r) == 71 and all(x["K0"] > energy_bound.per_turn(x["s"]) for x in r)
    assert min(x["mass_over_quantum"] for x in r) > 3.5 and min(x["pair_over_cutoff"] for x in r) > 2.5
    assert min(energy_bound.pair_floor(c)[0] for c in np.geomspace(1.03e-3, 100, 400)) >= 1


def test_floor_holds_for_solved_rings(rings):
    assert rings[0.].E > 4 * energy_bound.per_turn(1.)
    assert rings[1.].E < rings[0.].E                                  # the photon only lowers a neutral ring


def test_charged_solver_converges_and_is_gauge_invariant(rings):
    for x, g in rings.items():
        assert g.force < 2e-9
        K, M, C, *_ = g.forms(2, 1)
        assert g.gauge_leak < 1e-7
        assert abs(K - K.conj().T).max() < 1e-8


def test_energy_drop_equals_magnetic_energy(rings):
    """Linear response: switching the photon on lowers the ring by exactly the magnetic energy it builds up."""
    a, off = rings[0.], []
    for x in (.1, 1.):
        b = rings[x]
        v = b.F[7:10].ravel()
        W = float((v @ (b.fields(0, 1)[1][0] @ v)).real)
        off.append((a.E - b.E) / W - 1)
    assert abs(off[0]) < .01 and off[1] / off[0] == pytest.approx(10, rel=.1)   # exact for weak charge, first correction linear in x


def test_no_negative_direction_in_any_sector(rings):
    g = rings[0.]
    for par in (1, -1):
        t = sectors.tail(g, par, (16, 32, 64))
        assert t["quadratic_error"] < 1e-12 and t["p0"] is not None
        for p in (2, 3, 5, 8, t["p0"]):
            K, M, *_ = g.forms(p, par)
            assert sectors.negatives(K, M)[0] == 0


def test_counting_finds_negative_directions(rings):
    K, M, *_ = rings[0.].forms(2, 1)
    assert sectors.negatives(K, M, -1.)[0] > 0                        # eigenvalues below +1 exist and are counted


def test_counting_rules():
    n, s = sensitivity.events_for_claim(.5, .25)
    assert sensitivity.p_background(n, .5, .25) * 12 < 2.9e-7 <= sensitivity.p_background(n - 1, .5, .25) * 12
    assert sensitivity.events_for_exclusion(1e-6, 1e-7, 1e-6) == pytest.approx(np.log(20), abs=2e-3)


def test_no_ring_pair_below_threshold():
    r = stored("production/sensitivity.json")
    by = {x["machine"]: x for x in r["rings"]}
    assert all(by[k]["largest_n"] == 0 for k in ("FCC-ee 365", "ILC 500", "linear collider 1 TeV", "CLIC 3 TeV"))
    assert by["HL-LHC"]["largest_n"] == 3 and by["HL-LHC"]["rows"][2]["ceiling_pairs"] < .01


def test_lean_receipt():
    t = (A / "lean_check.txt").read_text()
    assert t.count("depends on axioms") == 17 and "sorry" not in t and "error" not in t


@pytest.mark.skipif(shutil.which("gcc") is None, reason="needs a C compiler")
def test_evolution_conserves(rings):
    import ring3d
    short = []
    for h in (.4, .3):
        b = ring3d.Box(6., 4.2 if h == .3 else 4., h, 1., .1)
        b.fill(rings[0.])
        short.append(4 - abs(b.energies()[2]))
    assert short[0] / short[1] == pytest.approx((4 / 3) ** 2, rel=.2)  # the lattice misses part of the degree, as h^2
    b.kick(1., 3)
    a = b.measure()
    b.run(.05, 40)
    c = b.measure()
    assert abs(c["K"] + c["V"] - a["K"] - a["V"]) < 1e-3
    assert abs(c["degree"] - a["degree"]) < .05 and c["gauss"] < 1e-4
