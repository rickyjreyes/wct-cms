"""Checks of experiments/wct_geometry on synthetic input and on stored histograms (no network)"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments/wct_geometry"))
AUDIT = ROOT / "audit/2026-12-26-geometry"

import prospective  # noqa: E402
import unfolded  # noqa: E402
from constrained import RANGE, Fit, wave  # noqa: E402
from spectra import OMEGA, PHASE  # noqa: E402
from study import HISTORICAL, Linear, cheb, full, templates  # noqa: E402


def test_frozen_constants():
    assert OMEGA == 7.025825825825827 and PHASE == -0.2313916852932179


@pytest.fixture(scope="module")
def dev():
    return templates()


def test_conventional_model_describes_development_data(dev):
    n, dy, hf, _ = dev
    f = Fit(n, dy, hf, 2).run()
    assert f.chi2 / f.ndf < 1.2


@pytest.mark.parametrize("size", [0.0, 0.05, HISTORICAL])
def test_injected_wave_is_recovered(dev, size):
    n, dy, hf, _ = dev
    g = full(Fit(n, dy, hf, 2).run()) * (1 + size * wave()[0])
    e, s, _ = Fit(g, dy, hf, 2).run().linear(wave()[:1])
    assert abs(e[0] - size) < 0.004 and s[0] < 0.006


def test_polynomial_turns_a_waveless_spectrum_into_a_wave(dev):
    n, dy, hf, _ = dev
    e, s, _ = Linear(full(Fit(n, dy, hf, 2).run()), cheb(7)).linear(wave()[:1])
    assert e[0] > 0.25 and e[0] / s[0] > 20


def test_file_choice_is_deterministic_and_excludes_opened():
    names = {"H": ["127Cx.root"] + [f"{i:04d}.root" for i in range(9)]}
    a, b = prospective.choose(names), prospective.choose({"H": names["H"][::-1]})
    assert a == b and len(a["H"]) == prospective.PER_RECORD and "127Cx.root" not in a["H"]


def test_unfolded_analysis_recovers_a_wave():
    lo = np.r_[15.0:60:5, 60:80:4, 101, 106, 110, 115]
    hi = np.r_[lo[1:14], 80, 106, 110, 115, 120]
    size = 0.123
    v = unfolded.theory(lo, hi, lambda m: 1 + size * np.cos(OMEGA * np.log(m) - PHASE))[0]
    r = unfolded.analyse(lo, hi, v, np.full(len(v), 0.03), 2)
    assert abs(r["locked"][0] - size) < 0.01


def test_table_parser():
    t = "Table 3: Summary of the measured values\n  15–20   2.0 × 102  1.0 × 100   3.0 × 10−1  4.0 × 10  5.0 × 101\nTable 4: Summary of the measured values"
    r, _ = unfolded.table3(t)
    assert np.allclose(r, [[15, 20, 200, 1, 0.3, 40, 50]])


def test_protocol_hashes():
    import hashlib
    h = json.loads((AUDIT / "protocol_b_hashes.json").read_text())["files"]
    for name, want in h.items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == want, name


def test_stored_evaluation_is_reproduced():
    old = json.loads((AUDIT / "prospective/result.json").read_text())
    new = prospective.evaluate(old["files"], ("H1", "H2", "G1", "G2"), first=True, mass=True, folder=AUDIT / "prospective")
    for p in ("P1", "P2", "P3", "P4", "P5"):
        assert new[p]["result"] == old[p]["result"], p
    assert new["P2"]["fits"]["d=2"]["amplitude"] == pytest.approx(old["P2"]["fits"]["d=2"]["amplitude"], abs=1e-4)
    assert new["P3"]["data"] == pytest.approx(old["P3"]["data"], abs=1e-6)


def test_ratio_six_is_impossible_for_spin_one_on_a_circle():
    for num, den in ((2, 3), (1, 2), (1, 1)):  # curvature weight w
        assert not any(den * m * m + num == 6 * (den * k * k + num) for m in range(400) for k in range(170))
