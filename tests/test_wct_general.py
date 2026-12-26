"""Checks of Protocol C: orbits, similarity, collective modes, the (y, v) plane fit and the dressed cross section (no network)"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ellipe

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments/wct_geometry"))
AUDIT = ROOT / "audit/2026-12-26-geometry"

import crosssection  # noqa: E402
import general  # noqa: E402
import protocol_c  # noqa: E402
from collective import fitted, inject, pipeline, reweighted, total  # noqa: E402
from plane_fit import LNM, Plane, cell_wave, region  # noqa: E402
from spectra import OMEGA, PHASE  # noqa: E402


def test_orbit_is_a_kepler_ellipse():
    o = general.orbit(lambda r: -1 / r, 2.0, 1, L=1.5)  # n = 3
    e = np.sqrt(1 - 1.5**2 / 9)
    assert o["E"] == pytest.approx(-1 / 18, rel=1e-8)
    assert o["length"] == pytest.approx(36 * ellipe(e * e), rel=1e-7)
    assert o["kappa"].mean() * o["length"] == pytest.approx(2 * np.pi, rel=1e-6)


def test_equal_shapes_depend_only_on_size():
    s = general.similarity()
    assert s["minimum"] == pytest.approx(s["expected"], rel=1e-9) and s["maximum"] == pytest.approx(s["expected"], rel=1e-9)


@pytest.fixture(scope="module")
def levels():
    return general.families()


def test_vortex_loop_modes_have_ratio_root_six_once(levels):
    E = levels["vortex loop (binormal flow)"]
    assert E[1] / E[0] == pytest.approx(np.sqrt(6), rel=1e-12)
    assert E[2] / E[1] == pytest.approx(np.sqrt(10 / 3), rel=1e-12)  # not a geometric progression


def test_bag_levels(levels):
    assert levels["bag, quark levels"][0] == pytest.approx(2.0428, abs=1e-4)
    assert levels["bag, gluon modes"][0] == pytest.approx(2.7437, abs=1e-4)


def test_protocol_c_hashes():
    for name, want in json.loads((AUDIT / "protocol_c_hashes.json").read_text()).items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == want, name


def test_files_follow_the_hash_order_and_are_new():
    d = protocol_c.choose()
    old = json.loads((AUDIT / "protocol_b_files.json").read_text())
    assert d == json.loads((AUDIT / "protocol_c_files.json").read_text())
    assert not any(set(d[p]) & set(old[p]) or any(f.startswith(protocol_c.OPENED) for f in d[p]) for p in d)


@pytest.fixture(scope="module")
def opened():
    return protocol_c.planes(AUDIT / "development/plane", protocol_c.OLD)


@pytest.mark.parametrize("sign", ["ss", "os"])
def test_plane_fit_finds_an_injected_mass_wave(opened, sign):
    a = fitted(total(opened, sign))[1]["locked"]
    b = fitted(sum(z["cells"] for z in inject(opened, sign, 0.123)))[1]["locked"]
    assert abs(a) < 0.02 and b - a == pytest.approx(0.123, abs=0.003)


def test_plane_fit_on_a_waveless_plane(opened):
    p = Plane(total(opened, "ss"), region(4, 75), 4, minimum=30)
    q = Plane(np.random.default_rng(3).poisson(p.full()).astype(float), region(4, 75), 4, minimum=30)
    e, s, _, _ = q.linear(cell_wave())
    assert np.all(np.abs(e) < 4 * s) and abs(q.chi2 / q.ndf - 1) < 0.1
    assert LNM.shape == q.shape


def test_structureless_same_sign_model_gives_the_historical_wave(opened):
    N = total(opened, "ss")
    p, _ = fitted(N)
    w, h, lost = reweighted(opened[0]["ss_key"], opened[0]["ss_n"], N, p.full(), p.use)
    assert lost < 1e-3
    assert pipeline(w)[0]["locked"] > 0.06 and pipeline(h)[0]["locked"] > 0.06


def test_cross_section_fit_recovers_wave_and_sample_ratio():
    T = crosssection.Theory("e")
    lo = np.r_[15.0:60:5, 60:76:4, 76, 81, 86, 91, 96, 101, 106, 110, 115]
    hi = np.r_[lo[1:], 120]
    v = T(lo, hi, 1.15, 1 + 0.123 * np.cos(OMEGA * np.log(T.m) - PHASE))[0]
    r = crosssection.analyse(lo, hi, v, np.full(len(v), 0.03), 2, "e", z=True)
    assert r["locked"] == pytest.approx(0.123, abs=0.01)
