from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments/detector"))
from study import bounds, curvature, profile, covariance

sys.path.pop(0)


def test_detector_box_and_chord():
    x = np.array([0.0, 0.2, 0.6, 1.0])
    t = np.cos(7 * x)
    w, c = bounds(np.arange(1.0, 5.0), t)
    np.testing.assert_allclose(
        [w @ t, w.sum(), c @ np.sign(c)], [1, 0, abs(c).sum()], atol=1e-12
    )
    assert abs(c @ (x * (1 - x))) <= 2 * curvature(x, c)
    np.testing.assert_allclose(
        curvature(np.array([0.0, 0.5, 1.0]), np.array([0.0, 1.0, 0.0])), np.sqrt(1 / 48)
    )


def test_detector_rank():
    s = np.tile([1.0, 0.0], 4)
    X = np.eye(8)[:, 1::2]
    V = np.eye(8)
    assert profile(s, V, s, np.column_stack([X, s])) is None
    np.testing.assert_allclose(
        profile(2 * s, V + np.outer(s, s), s, X), [2, np.sqrt(1.25)]
    )
    np.testing.assert_allclose(covariance(np.eye(2)), [[1, -1], [-1, 1]])


def test_trigger_partition():
    import csv

    folder = Path(__file__).resolve().parents[1] / "experiments/detector"

    def records(name):
        with (folder / (name + ".csv")).open() as f:
            return list(csv.DictReader(f))

    amplitudes = {row["file"]: float(row["A"]) for row in records("bounds")}
    rows = records("trigger")
    assert [r["file"] for r in rows] == list(amplitudes)
    for row in rows:
        label = row["file"]
        assert (
            0
            < int(row["iso_pairs"])
            <= int(row["any_inspected_path"])
            <= int(row["pairs"])
        )
        assert (row["proxy_pairs"] == "unavailable") == label.startswith("G")
        np.testing.assert_allclose(
            float(row["iso_allocated_A"]) + float(row["rest_allocated_A"]),
            amplitudes[label],
        )
