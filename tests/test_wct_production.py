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


def same(a, b, rel=1e-8):
    """Equal up to rounding: other machines differ in the last digits of a fit."""
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(same(a[k], b[k], rel) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(same(x, y, rel) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, (int, float)) and not isinstance(b, bool):
        return abs(a - b) <= rel * max(abs(a), abs(b)) + 1e-12
    return a == b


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


def test_real_form_changes_no_level(rings):
    import realform
    from scipy.sparse.linalg import eigsh
    K, M, *_ = rings[0.].forms(2, 1)
    a, b = realform.real(K, M)
    assert a.dtype == float and abs(a - a.T).max() < 1e-12
    e = [np.sort(eigsh(p.tocsc(), k=4, M=q.tocsc(), sigma=-.01)[0]) for p, q in ((K, M), (a, b))]
    assert np.abs(e[0] - e[1]).max() < 1e-12
    assert sectors.negatives(a, b, -1.)[0] == sectors.negatives(K, M, -1.)[0]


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


def test_amended_runs_confirm_the_field_formulas():
    v = stored("verdicts/amended.json")
    assert all(q["passed"] for q in v["G1b"].values())
    assert all(abs(q["extrapolated"] - 1) < .05 for q in v["G1b"].values())


def test_relations_hold_on_solved_rings():
    v = stored("verdicts/amended.json")
    assert not v["G2"]["x=0 r+"]["passed"]                          # the failure under Amendment 2 stays on record
    assert all(q["passed"] and abs(q["extrapolated"]) < .02 for q in v["G2_amendment3"].values())
    assert all(q["passed"] and q["change_passed"] for k, q in v["G2"].items() if not k.startswith("x=0"))
    assert all(q["passed"] for q in v["G3"].values())


def test_bending_stiffness_changes_sign():
    r = stored("theory/stiffness.json")
    b = {(v["s"], v["m2"], v["mesh"], v["box"]): v["B"] for v in r}
    fine = [v for k, v in b.items() if k[:2] == (.1, .1)]
    assert max(fine) < 0 and max(fine) - min(fine) < 1e-3
    assert b[.25, .1, 200, 12.] > 0


def test_spin_and_rate_separate_scalar_from_fermion():
    import identity
    for b in (.3, .6, .9, .99):
        s = identity.spin(b)
        assert s["rate_ratio"] > 4 and s["events_3_sigma"] < 80


def test_stability_scores_keep_the_frozen_failure():
    v = stored("verdicts/stability.json")
    assert len(v["G5"]) == 8 and all(q["passed"] and q["every_sector"] for q in v["G5"].values())
    assert not any(q["passed"] for q in v["G6b"].values())            # as frozen: failed, and stays so
    assert not any(q["passed"] for q in stored("verdicts/stability_frozen.json")["G6b"].values())
    r = v["refined"]
    assert set(r["G6b"]) == {"kick01", "kick03"}
    for q in r["G6b"].values():
        assert q["passed"] == all(q["conditions"].values())
        assert q["turns"] == [-6] and q["gap"] == 0                    # whole ring, integer ring number at every sample
    assert r["G6b"]["kick01"]["passed"]
    k = r["G6b"]["kick03"]                                            # the amended test fails too: energy drift and lattice degree
    assert not k["passed"] and [a for a, b in k["conditions"].items() if not b] == ["energy", "ratio"]
    assert set(r["G6a"]) == {"mode_in", "mode_out"} and all(q["passed"] for q in {**v["G6a"], **r["G6a"]}.values())


def test_stability_scores_follow_from_the_stored_runs(tmp_path):
    import stability_verdicts
    new = stability_verdicts.main(A / "stability", A / "charged_scan/s1_m.1_n6_x0_h.25_far6.json", tmp_path / "v.json")
    assert same(json.loads(json.dumps(new)), stored("verdicts/stability.json"))


def test_compact_states_lie_above_rings():
    g = stored("verdicts/stability.json")["refined"]["G7"]
    assert set(g) == {str(n) for n in range(1, 7)}
    for n in range(3, 7):
        rows = [w for w in g[str(n)]["compact"] if w["difference"] is not None]
        assert rows and all(w["difference"] > 0 for w in rows), n


def test_negative_directions_at_other_couplings():
    r = stored("verdicts/stability.json")["sectors_at_other_couplings"]
    for k, v in r.items():
        assert v["every_sector"], k
        if v["B"] < 0:
            assert v["negative"]                                       # the ring buckles where the line has negative bending stiffness
        elif k not in ("full_n6_s.3_e", "full_n6_s.3_e_h.125", "full_n10_s.3_e"):
            assert not v["negative"], k
    assert r["full_n6_s.3_e"]["negative"] and not r["full_n6_s.3_e_h.1"]["negative"]   # coarse mesh only
    assert r["full_n10_s.3_e"]["negative"] == {"2": 1} and not r["full_n10_s.3_e_h.075"]["negative"]               # the prediction for mesh 0.1 failed
    low = stored("boundary/low_n10_m.1.json")["rows"][-1]              # s = 0.1: the count on one coarse mesh missed two waves
    assert "2" not in r["full_n10_s.1_e"]["negative"] and low["s"] == .1 and all(m["2+"] < 0 and m["2-"] < 0 for m in low["meshes"])


def test_bending_stiffness_boundary():
    r = stored("theory/stiffness_boundary.json")
    assert len(r) == 9 and all(.179 < v["s0"] < .205 and abs(v["shift_of_root"]) < 1e-4 and v["sound2"] > 0 for v in r)
    t = coupled_ring.line(.1945, 1.)                                   # just above the stored root at m2 = 1, solved afresh
    assert 0 < t.bending()["B"] < .02


def test_mode_sum_agrees_with_closed_forms():
    import loop_modes as m
    a, b = m.Ring(m.A, 9), m.Ring(m.A * (1 + m.mp.mpf(10) ** -15), 6)
    for p in (1, 2):
        c = m.closed(p)
        assert abs(m.static(a, b, p, False) - c["F"]) < 1e-12 and abs(m.static(a, b, p, True) - c["G"]) < 1e-12
        assert abs(m.inertia(a, b, p, False) - c["k_out"]) < 1e-12 and abs(m.inertia(a, b, p, True) - c["k_in"]) < 1e-12
    s = stored("theory/loop_modes.json")
    assert s["largest_difference"] < 1e-12 and len(s["rows"]) == 10
    assert all(abs(float(v)) < 1e-12 for v in s["rigid_motion"].values())


def test_second_derivation_of_rates_and_cutoff():
    import production_checks as c
    want = rates.ee(1500., 400.)
    assert c.spinors(1500., 400., -1., -.5, 1.) == pytest.approx(float(want), rel=1e-10)
    f = c.photons(np.random.default_rng(5))
    assert f["gauge_leak"] < 1e-12 and all(v["helicity_sum"] == pytest.approx(v["formula"], rel=1e-10) for v in f["fusion"])
    for v in c.goldstones((0., .045)):
        assert v["independent"] == pytest.approx(v["frozen"], rel=1e-9)
    r = [q for v in stored("production/independent.json")["slepton_table"] for q in v["ratio"]]
    assert .95 < min(r) and max(r) < 1.15


def test_threshold_ratio_is_a_sample_not_a_bound():
    w = stored("production/cutoff_window.json")
    by = {v["k"]: v for v in w["rows"]}
    assert w["points"] == 66 and by[1.]["sampled"] == pytest.approx(3.553, abs=1e-3)
    assert by[1.]["at"]["cutoff_over_m"] < 2                           # the least ratio sits where even one pair of quanta is above the cutoff
    assert by[1.]["proved_pair_threshold_over_nm"] == 1. and by[4.]["sampled"] > 6.5 and by[4.]["rate_below_cutoff"] > .85


def test_chances_are_combined_by_fisher():
    from scipy.stats import chi2
    d = stored("production/identification.json")
    a, b = d["pair"]["p"]
    assert d["pair"]["fisher"] == pytest.approx(chi2.sf(-2 * np.log(a * b), 4))
    assert d["pair"]["fisher"] > 10 * a * b and d["pair"]["fisher_sigma"] < 5          # a product of p-values is not a p-value
    for r in d["rows"]:
        for k in ("log-uniform", "uniform", "doublets"):
            c = r[k]
            assert all(0 < v["p"] < .5 for v in c.values())
            assert "8" not in c or c["8"]["p"] > 5 * c["4"]["p"]                       # free choice among eight lines costs a large factor


def test_refined_score_is_labelled_and_holdout_is_prospective():
    import refined
    v = stored("verdicts/refined.json")
    assert v["status"].startswith("retrospective")
    assert json.loads(json.dumps(refined.score())) == v
    h = v["holdout"]
    assert {k: q["predicted"] for k, q in h.items()} == stored("theory/holdout_prediction.json")["predicted"]
    for k, q in h.items():
        assert q["passed"] == (abs(q["found"] - q["predicted"]) < (.01 if k.startswith("shift") else .005))


def test_solver_misses_no_level_and_matches_the_first_solver():
    for f in ("charged_n10_x1_h.2", "charged_n10_x1_h.16", "charged_n10_x3_h.16"):
        for v in stored(f"checks/{f}.json")["levels"].values():
            assert v["below_zero"] == 0 and v["inside_window"] == v["listed"] and abs(v["other_gauge_weight"]) < 1e-9 and v["leak"] < 1e-9
    hs, x = (".16", ".125", ".1"), np.array([.16, .125, .1]) ** 2
    a = [stored(f"checks/first_n10_h{h}_wall9.json")["omega2"] for h in hs]
    b = [{w["level"]: w["omega2"] for w in stored(f"charged_scan/s1_m.1_n10_x0_h{h}_far6.json")["rows"]} for h in hs]
    for k in ("2+", "2-", "3-", "3+"):
        p, q = (np.polyfit(x, [r[k] for r in d], 1)[1] for d in (a, b))
        assert p == pytest.approx(q, rel=3e-4), k


def test_solved_rings_buckle_only_near_the_boundary(tmp_path):
    import shutil as sh
    from boundary_rings import summary
    sh.copytree(A / "boundary", tmp_path / "b")
    new = summary(tmp_path / "b")
    assert same(json.loads(json.dumps(new)), stored("boundary/summary.json"))
    s0 = {v["m2"]: v["s0"] for v in stored("theory/stiffness_boundary.json")}
    at = {(d["n"], d["m2"]): d["crossing"] for d in new}
    assert at[6, .1]["s"] > at[10, .1]["s"] > s0[.1]                   # smaller rings need a larger s
    assert all(c["level"] == "2+" for (n, _), c in at.items() if c and n <= 10)         # the oval goes first
    counted = [v for v in stored("verdicts/stability.json")["sectors_at_other_couplings"].values() if v["B"] > 0]
    fine = {(d["n"], d["m2"], r["s"]): r["levels"] for d in new for r in d["rows"]}
    for v in counted:                                                 # every coupling called stable: levels positive beyond the error of the extrapolation
        assert min(a - e for a, e in fine[v["n"], v["m2"], v["s"]].values()) > 0, (v["n"], v["s"], v["m2"])
    for d in new:
        for r in d["rows"]:
            low = min(v[0] for v in r["levels"].values())
            assert low < 0 if r["B"] < -.05 else True, (d["n"], r["s"])


def test_energy_drift_of_the_kick_is_the_missing_wall_term():
    steps = [stored(f"stability/diag_kick03_dt{x}.json")["energy_change_max"] for x in (".06", ".03", ".015")]
    assert abs(steps[2] / steps[1] - 1) < .05                          # not the time step
    log = stored("stability/diag_wall_kick03_dt.03.json")["log"]
    old, full = [m["K"] + m["V"] for m in log], [m["K"] + m["V"] + m["wall"] for m in log]
    drift = lambda e: max(abs(v / e[0] - 1) for v in e)
    assert abs(drift(old) - steps[1]) < 1e-9 and drift(full) < 1e-5
    long, scored = stored("stability/diag_wall_kick03_h.2.json"), stored("stability/kick03_h.2.json")           # the scored run once more, with the term recorded
    assert [m["K"] for m in long["log"]] == [m["K"] for m in scored["log"]]
    assert drift([m["K"] + m["V"] + m["wall"] for m in long["log"]]) < 7e-5 < 1e-4 < scored["energy_change_max"]


@pytest.mark.skipif(shutil.which("gcc") is None, reason="needs a C compiler")
def test_fast_time_step_equals_the_reference(rings):
    import ring3d
    end = []
    for fast in (False, True):
        b = ring3d.Box(6., 4., .4, 1., .1)
        b.fill(rings[0.])
        b.kick(1., 3)
        b.run(.05, 10, fast=fast)
        end.append((b.f.copy(), b.p.copy()))
    assert max(np.abs(x - y).max() for x, y in zip(*end)) < 1e-12


def test_scorecard_and_receipts_match_the_stored_files(tmp_path):
    import hashlib
    import scorecard
    scorecard.main(tmp_path / "s.md")
    assert (tmp_path / "s.md").read_text() == (ROOT / "experiments/wct_production_closure/reports/06_scorecard.md").read_text()
    r = stored("receipts.json")
    assert r["mathematical"]["lean"] == dict(version="4.23.0", theorems=17, errors=0, sorry=False)
    assert r["empirical"]["datasets_opened"] == r["empirical"]["reserved_files_opened"] == 0 and r["empirical"]["significance_claimed"] is None
    for f, h in r["files"].items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f
