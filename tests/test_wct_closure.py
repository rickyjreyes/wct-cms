"""Checks of the closure study: identities, ring modes, time law, selection rules and the simulation test (no network)"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as la

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "experiments/wct_closure"), str(ROOT / "experiments/wct_geometry")]
AUDIT = ROOT / "audit/2026-12-26-closure"

import filament  # noqa: E402
import observable  # noqa: E402
import simulated  # noqa: E402
import symbolic  # noqa: E402


def test_frozen_files_are_unchanged():
    for f, h in json.loads((AUDIT / "protocol_d_hashes.json").read_text()).items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f


@pytest.mark.parametrize("f", [symbolic.frame_locked, symbolic.circle_levels, symbolic.bending, symbolic.modes, symbolic.time_law])
def test_identities(f):
    assert all(f().values())


@pytest.fixture(scope="module")
def ring():
    return filament.ring(4.0, 0.1, 20, 998.0, 11.166, half=20.0, h=0.9)


def lowest(s, v, o, p, odd):
    return la.eigh(s.second(v, o["nu"], p, odd), eigvals_only=True, subset_by_index=[0, 0])[0]


def test_ring_solves_the_field_equation(ring):
    s, v, o = ring
    assert o["res"] < 1e-10
    assert o["E"] / o["M"] == pytest.approx(-0.29842, abs=2e-5)          # finer grid of ring_study.py
    assert filament.bulk(4.0, 0.1)["e"] < o["E"] / o["M"] < filament.bulk(4.0, 0.1)["spread"]


def test_modes_of_the_ring(ring):
    s, v, o = ring
    tilt, w2, w3 = (lowest(s, v, o, p, 1) for p in (1, 2, 3))
    assert abs(tilt) < 1e-5                                             # a tilt costs nothing
    assert ((w3 - tilt) / (w2 - tilt)) ** 0.5 == pytest.approx(2.2924, abs=0.01)
    assert np.abs(s.slope(v, s.lap())[1] - o["nu"] * v).max() < 1e-9


def test_second_variation_matches_finite_differences(ring):
    s, v, o = ring
    rng = np.random.default_rng(0)
    x = v * np.cos(0.3 * s.X + rng.uniform()) * np.cos(0.2 * s.Z)
    L, t = s.lap(), 1e-4
    g = lambda y: s.slope(y, L)[1] - o["nu"] * y
    assert np.allclose((g(v + t * x) - g(v - t * x)) / (2 * t), s.real(v, o["nu"]) @ x, atol=1e-5 * np.abs(x).max())


def test_large_rings_approach_sqrt6():
    o = observable.main()
    for c in "abc":
        r = [x["r32"] for x in sorted((x for x in o["rings"] if x["case"] == c), key=lambda x: x["R"])]
        assert r == sorted(r) and r[-1] < 6**0.5
        assert o["limits"][c]["r32"] == pytest.approx(6**0.5, rel=0.012)


def test_net_current_splits_the_modes_but_keeps_the_product():
    t = json.loads((AUDIT / "theory/tubes.json").read_text())[0]
    for n in (20, 40):
        c = json.loads((AUDIT / f"theory/current_{n}.json").read_text())
        base = c["rows"][0]
        for r in c["rows"]:
            assert r["imaginary"] < 1e-9
        r = c["rows"][1]
        assert -np.prod(r["l2"]) == pytest.approx(-np.prod(base["l2"]), rel=0.02)
        assert sum(r["l2"]) == pytest.approx(r["G"] * c["mu"] * c["q"] * 2 / c["R"] / t["S"], rel=0.07)


def test_two_and_three_quantum_modes_need_spin():
    o = observable.main()["neutral_n20"]
    assert not {"out 2", "out 3", "in 2", "in 3"} & {x["state"] for x in o["allowed"]}
    assert "out 2 + out 3" in {x["state"] for x in o["allowed"]}
    assert all(r < o["w3"] / o["w2"] for r in o["mass_ratio"].values())


def test_simulation_result_follows_from_the_stored_histograms():
    z, r = np.load(simulated.OUT / "histograms.npz"), json.loads((simulated.OUT / "result.json").read_text())
    for c in ("ss", "os_non"):
        h, v = z[f"qcd_{c}"], z[f"qcd_{c}_2"]
        assert np.allclose(simulated.vector(h * h.sum() / v.sum()), r[c]["simulation"])
        assert np.allclose(np.median([simulated.vector(x) for x in z[f"data_{c}"]], 0), r[c]["data"])
    assert all(r[c]["holm"] >= r[c]["p_no_wave"] for c in r)
