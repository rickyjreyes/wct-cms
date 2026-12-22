import csv
import sys
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[1] / "experiments/identifiability"
sys.path.insert(0, str(D))
from run import BASE, PHI, W, blind_score, contrasts
from selection import scan


def test_projection_and_scan():
    d = np.genfromtxt(BASE / "G2/spectrum.csv", delimiter=",", names=True)
    mask = d["analysis_mask"] > 0
    x = np.log(d["mass_center"][mask])
    b = d["background"][mask]
    t = np.cos(W * x - PHI)
    weights = np.stack(list(dict(contrasts(x, b, t)).values()))
    np.testing.assert_allclose(weights @ t, 1, atol=1e-9)
    np.testing.assert_allclose(weights @ np.sqrt(b), 0, atol=1e-7)
    scores = blind_score(
        d["count"][None], d["mass_center"], mask, np.sqrt(b), t, weights
    )
    assert abs(scores[0, 0] - 0.97083010265) < 1e-8
    z = d["residual"][mask]
    spectrum = (((z - z.mean()) @ scan(x)).reshape(-1, 2) ** 2).sum(axis=1)
    assert abs(spectrum.max() - 155.3995104564) < 1e-7


def test_blind_receipt():
    scores = np.loadtxt(D / "blind.csv", delimiter=",", skiprows=1)
    key = np.loadtxt(D / "truth.csv", skiprows=1, dtype=int)
    assert scores.shape == (12000, 7)
    np.testing.assert_array_equal(np.bincount(key), np.full(12, 1000))
    with (D / "tails.csv").open() as f:
        records = list(csv.DictReader(f))
    for index, row in enumerate(records[::7]):
        values = scores[key == 3 * index, 0]
        assert (values >= float(row["observed"])).sum() == int(row["exceedances"])
        assert (values >= 0.970861774600961).sum() == int(row["exceedances"])
