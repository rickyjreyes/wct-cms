"""Checks of the observable-completion study: frozen files, identities, ring levels, rates, self-field, statistics, recorded results (no network)"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "experiments/wct_observable_completion"), str(ROOT / "experiments/wct_spectrum"), str(ROOT / "experiments/wct_closure")]
AUDIT = ROOT / "audit/2026-12-31-observable"

import finite_size  # noqa: E402
import healthy_modes  # noqa: E402
import kinetic_metrics  # noqa: E402
import loop_worldsheet  # noqa: E402
import momentum_test  # noqa: E402
import pair_endpoints  # noqa: E402
import pair_limits  # noqa: E402
import photon_boxes  # noqa: E402
import photon_transitions  # noqa: E402
import registry  # noqa: E402
import relativistic_ring  # noqa: E402
import self_field  # noqa: E402
import tied_string  # noqa: E402
import vacuum_kernel  # noqa: E402


def load(f): return json.loads((AUDIT / f).read_text())


@pytest.mark.parametrize("f", ["audit/2026-12-26-geometry/protocol_b_hashes.json", "audit/2026-12-26-geometry/protocol_c_hashes.json", "audit/2026-12-26-closure/protocol_d_hashes.json",
                               "audit/2026-12-26-spectrum/protocol_e_hashes.json", "audit/2026-12-31-observable/protocol_f_hashes.json",
                               "audit/2026-12-31-observable/protocol_f_amendment_1_hashes.json", "audit/2026-12-31-observable/protocol_f_amendment_2_hashes.json"])
def test_frozen_files_are_unchanged(f):
    for name, h in _flat(json.loads((ROOT / f).read_text())):
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == h, name


def _flat(d):
    for k, v in d.items():
        if isinstance(v, dict):
            yield from _flat(v)
        elif isinstance(v, str) and len(v) == 64 and (ROOT / k).is_file():
            yield k, v


def test_registry_is_what_the_code_gives():
    assert json.loads(json.dumps(registry.rows())) == load("registry.json")["predictions"]


@pytest.mark.parametrize("module", [kinetic_metrics, loop_worldsheet])
def test_symbolic_identities(module):
    r = module.symbolic()
    zero = [str(v) for v in r.values() if not isinstance(v, (dict, list, tuple)) and str(v) in ("0", "True")]
    assert zero and "False" not in map(str, r.values())


def test_wave_kernel_is_not_a_vacuum_response():
    for a, m in ((4., .3726), (1., .6502)):
        assert vacuum_kernel.excess(a, m) > 2 and vacuum_kernel.least_error(a, m) > .3
    m = vacuum_kernel.medium()
    assert m["kernel"] == 0 and m["least"] == 0


def test_only_a_relativistic_field_has_one_speed_of_light():
    r = load("theory/kinetic_metrics.json")
    assert abs(r["control"]["c2"] - 1) < 1e-9
    assert max(b["c2"] for b in r["balls"]) < .2 and max(t["c2_out"] for t in r["tube"]) < .5


def test_healthy_line_loses_its_tension_and_has_no_negative_direction():
    t, sound = tied_string.rest(1.3, 1.7, n=120)
    assert abs(t.T) < 1e-9 and t.q == pytest.approx(1.521, abs=.003) and 0 < sound < 1
    assert t.bending()["B"] == pytest.approx(3.44, rel=.01)
    for l in range(3):
        for k in (0., .4, 1.):
            assert t.lowest(l, k)[0] > -1e-6


def test_healthy_ring_modes_from_the_field_equations():
    t, _ = tied_string.rest(1.3, 1.7, n=150)
    g = healthy_modes.Rest(t, 4, .25, 5.).solve()
    assert g.force < 1e-8
    # the lattice energy does not change under a gauge transformation
    F, c = g.F.reshape(7, *g.sh).copy(), .3 * np.sin(np.arange(g.sh[0]))[:, None] * np.cos(.4 * np.arange(g.sh[1]) + .2) * (np.arange(g.sh[1]) > 0)
    x, y = F[0].copy(), F[1].copy()
    F[0], F[1] = x * np.cos(c) - y * np.sin(c), y * np.cos(c) + x * np.sin(c)
    F[4, :-1] += np.diff(c, axis=0) / g.h
    F[6, :, 1:] += np.diff(c, axis=1) / g.h
    F[6, :, 0] += 2 * c[:, 0] / g.h
    assert g.energy(F.reshape(7, -1))[0] == pytest.approx(g.E, rel=1e-12)
    m = {k: g.modes(*k, k=2) for k in ((0, 1), (0, -1), (1, 1), (2, 1), (2, -1))}
    assert abs(m[0, 1]["omega2"][0]) < 1e-9                           # phase
    assert max(abs(m[k]["omega2"][0]) for k in ((0, -1), (1, 1))) < 2e-3      # shifts, up to the grid
    assert 0 < m[2, 1]["omega2"][0] < m[2, -1]["omega2"][0]
    assert max(r["gauge_leak"] for r in m.values()) < 1e-8


def test_recorded_ring_levels():
    for r in load("theory/finite_size.json")["rows"]:
        assert min(r["omega2"].values()) > 0 and max(map(abs, r["zero_modes"])) < 5e-6
        if r["n"] == 10:
            assert (np.abs(np.array(r["C"]) - finite_size.C) < 1.1 * finite_size.DC).all()
    for f in AUDIT.glob("theory/healthy_ring_*_.2.json"):
        r = json.loads(f.read_text())
        assert .9 < r["excess"] / r["predicted"] < 1.01


def test_thin_ring_law_in_the_control_field():
    assert relativistic_ring.law(2, -1) / relativistic_ring.law(2, 1) == pytest.approx(5 / 3)
    assert relativistic_ring.law(3, 1) / relativistic_ring.law(2, 1) == pytest.approx(8)
    assert relativistic_ring.law(3, -1) / relativistic_ring.law(2, 1) == pytest.approx(10)
    r = load("theory/ring_rest_20.json")
    assert abs(r["inertia_axis"] - 1) < 2e-6 and abs(r["inertia_plane"] - 1) < 2e-6
    assert all(.98 < m["ratio"] < 1 for m in r["modes"] if m["ratio"])


def test_rates_shapes_and_branching():
    for kind, p, x in (("out", 2, .4), ("in", 2, .6)):
        _, s = photon_transitions.share(kind, p, kR=.02, xs=np.array([0., x]))
        assert s[1] == pytest.approx(float(photon_transitions.shape(kind, p, x)), rel=1e-4)
    assert str(photon_transitions.width_ratio()) == "39/3500"
    for l in (2, 3):
        for c in (-1, 1):
            assert sum(photon_transitions.band(l, 2, c).values()) == 1


def test_self_field_numbers():
    for p in (1, 2, 3):
        assert self_field.second(p, False, .03, 1200) == pytest.approx(self_field.F(p), abs=.012 * max(self_field.F(p), .01))
        assert self_field.second(p, True, .03, 1200) == pytest.approx(self_field.G(p), abs=.012 * max(self_field.G(p), .01))
    assert np.allclose(self_field.log_ratios(0.), finite_size.THIN)


def test_box_and_pair_likelihoods():
    a, b = photon_boxes.box(5., .2), photon_boxes.box(5., .2)
    assert np.allclose(a, b) and a.sum() == pytest.approx(1, abs=.02)
    e = np.geomspace(1, 60, 60)
    fit = pair_endpoints.Fit(np.full(59, 5.))
    S = pair_endpoints.levels(8., e)
    n = np.full(59, 5.) + np.array([40, 0, 10, 0]) @ S
    v, x = fit.nll(n, S)
    assert np.allclose(x[:4], [40, 0, 10, 0], atol=1e-4) and (x[:4] >= 0).all()
    assert v <= fit.nll(n, S[:0])[0]


def test_limits_reproduce():
    r = load("empirical/pair_limits_f2.json")
    x = next(q for q in r["rows"] if q["level"] == "2-" and q["end_point"] == 12.)
    o, e = pair_limits.limit(pair_endpoints.density("2-", 12., pair_limits.EDGE), pair_limits.OBS.sum(0), pair_limits.B.sum(0), pair_limits.SB.sum(0))
    assert (o, e) == pytest.approx((x["limit_pairs"], x["expected"]), rel=1e-4)
    assert r["blind"] is False


def test_momentum_test_finds_a_drift_and_the_verdict_holds():
    rng = np.random.default_rng(0)
    spec = momentum_test.PEAKS["jpsi"]
    m = np.r_[3.105 * (1 + .01 * rng.normal(size=20000)), rng.uniform(*spec["window"], 8000)]
    r = momentum_test.peak_fit(m, spec)
    assert r["M"] == pytest.approx(3.105, abs=.002)
    for v in load("empirical/momentum_f1.json")["resonances"].values():
        assert abs(v["kappa_minus_1"]) + 5 * v["error"] < .01


def test_no_significance_is_claimed():
    e = load("experiments.json")
    assert not any(r["eligible"] for r in e["rows"] if "CMS 2016" in r["name"] or "Belle" in r["name"])
    s = load("statistics/summary.json")
    assert next(r for r in s["null"]["rows"] if r["q"] == 25)["z_global"] < 5
