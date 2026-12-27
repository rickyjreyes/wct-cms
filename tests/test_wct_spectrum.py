"""Checks of the spectral derivation: identities, finite-winding law, stability of loops, ladder, photon rules, frozen comparison (no network)"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "experiments/wct_spectrum"), str(ROOT / "experiments/wct_closure")]
AUDIT = ROOT / "audit/2026-12-26-spectrum"

import collective_operator as co  # noqa: E402
import compare  # noqa: E402
import identities  # noqa: E402
import ladder  # noqa: E402
import loop_geometry  # noqa: E402
import ring_law  # noqa: E402
import transitions  # noqa: E402


def load(f): return json.loads((AUDIT / f"theory/{f}.json").read_text())


def test_frozen_files_are_unchanged():
    for f, h in json.loads((AUDIT / "protocol_e_hashes.json").read_text()).items():
        assert hashlib.sha256((ROOT / f).read_bytes()).hexdigest() == h, f


@pytest.mark.parametrize("f", [identities.operator, identities.slope_operator, identities.self_field, identities.tower])
def test_identities(f):
    assert all(f().values())


def test_straight_tube_fixes_finite_winding():
    for r in ring_law.main():
        if r["n"] == 40:
            assert r["ratio32"] == pytest.approx(r["ratio32_predicted"], rel=0.007)
            assert 1.25 < r["seven_fifths"] < 1.4
            assert r["E0"] == pytest.approx(r["E0_from_current"], rel=0.05)
    a = [r["seven_fifths"] for r in ring_law.main() if r["case"] == "a"]
    assert a == sorted(a)


def test_only_the_single_circle_is_stable():
    r = loop_geometry.main()
    assert min(r["circle"][1]) > -1e-8
    assert min(r["circle"][2]) < -1 and min(r["circle"][3]) < -1 and min(r["figure_eight"]["levels"]) < -1


def test_current_splits_modes_and_product_is_kept():
    c = load("tube_a")
    free = co.modes(c, 200.0, 2)[1], co.modes(c, 200.0, 3)[1]
    for G in (0.01, 1.0):
        two, three = co.modes(c, 200.0, 2, G)[1], co.modes(c, 200.0, 3, G)[1]
        assert np.prod(three) / np.prod(two) == pytest.approx(6.0)
        assert np.prod(two) == pytest.approx(np.prod(free[0]))
    assert abs(free[1][0] / free[0][0]) == pytest.approx(6**0.5)


def test_operator_matches_full_second_variation_with_current():
    for p in (2, 3):
        for r in load(f"current_in_plane_{p}")["rows"][:3]:
            assert np.allclose(r["full"], r["operator"], rtol=0.13)
            assert r["imaginary"] < 1e-9


def test_three_dimensional_evolution():
    w = json.loads((ROOT / "audit/2026-12-26-closure/theory/rings_a1.json").read_text())[0]["out"]
    for a in ("0.3_1", "1.5_1"):
        e = load(f"evolution_{a}")
        assert e["fit"]["2"]["omega"] == pytest.approx(w[0] ** 0.5, rel=0.005)
        assert e["fit"]["3"]["omega"] == pytest.approx(w[1] ** 0.5, rel=0.005)
        assert e["energy_drift"] < 1e-4


def test_ladder_decrement():
    t = ladder.tower()
    e = np.array(t["shell"])
    assert np.log(e[40] / e[41]) - 3 * np.log(41.5 / 40.5) == pytest.approx(2 * t["theta"], abs=0.003)
    assert np.allclose(np.array(t["direct"])[3:], e[4:7], rtol=0.12)


def test_photon_rules():
    assert not any(transitions.one_photon(m) for m in ("out2", "out3", "out4", "in2", "in3"))
    assert transitions.one_photon("st1") and transitions.one_photon("out2", "out3")
    assert [transitions.multipole(m) for m in ("out2", "out3", "in2", "in3")] == ["M2", "M3", "E2", "E3"]
    x = np.linspace(-40, 0, 400001)                                    # numerical Fourier integral of the edge derivative
    d = np.gradient(transitions.edge(np.exp(x), 2), x)
    assert abs(np.trapezoid(d * np.exp(7j * x), x)) == pytest.approx(transitions.response(7.0, 2), rel=1e-3)


def test_width_ratio():
    N2 = lambda p: np.prod(np.arange(2 * p + 1, 0, -2.0)) / np.prod(np.arange(2 * p, 0, -2.0))
    c = lambda p: (p + 1) / p / np.prod(np.arange(2 * p + 1, 0, -2.0)) ** 2
    w = 6**0.5                                                         # w3/w2; zero-point amplitude squared goes as 1/w
    assert c(3) / c(2) * N2(3) / N2(2) * 9 / 4 * w**7 / w == pytest.approx(72 / 7)


def test_map_does_not_explain_the_recurrence():
    r = compare.main()
    assert not r["map_explains_recurrence"]
    assert not any(r[k]["passed"] for k in ("E1_frequency", "E2_charge", "E3_size", "E4_regularity"))
