"""Retrospective amplitude audit. Execute from the repository root."""

import csv
import hashlib
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import BSpline
from scipy.stats import norm, beta
from cms_wct.background import make_histogram, robust_smooth_background
from cms_wct.locked import fit_phase_locked_waveform
from cms_wct.signature import weighted_linear_sinusoid

OUT = Path(__file__).parent
BASE = Path("audit/2026-09-06/baseline")
WINDOWS = ((2.9, 3.3), (3.55, 3.85), (8.5, 11.5), (80, 100))
W, PHI = 7.025825825825827, -0.2313916852932179
FAMILIES = ["cheb_d7", "spline_s1", "pois_poly12", "pspline_16_0.1"]
LABELS = ["H1", "H2", "G1", "G2"]
N = 1000


def save(name, header, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def background(m, y):
    return robust_smooth_background(m, y, excluded_windows=WINDOWS)[0]


def replay():
    rows = []
    vectors = []
    for label, old in zip(LABELS, [75.7616, 118.9148, 115.8921, 126.2832399542]):
        d = np.genfromtxt(BASE / label / "spectrum.csv", delimiter=",", names=True)
        mask = d["analysis_mask"].astype(bool)
        for source in ["archive", "CERN", "avx2", "reduced"]:
            if source == "archive":
                masses = np.load(BASE / (label + "_masses.npz"))["masses"]
            else:
                suffix = "" if source == "CERN" else "_" + source
                path = Path("/tmp/cms_" + label + suffix + ".npy")
                if not path.exists():
                    continue
                masses = np.load(path)
            y, _, m = make_histogram(masses, 2, 120, 350, True)
            b = background(m, y)
            if source == "archive":
                np.testing.assert_array_equal(y, d["count"])
                np.testing.assert_allclose(b, d["background"], rtol=1e-9)
                vectors.append(((y - b) / np.sqrt(b))[mask])
            assert (b[mask] >= 5).all()
            x = np.log(m[mask])
            z = ((y - b) / np.sqrt(b))[mask]
            if label == "G2":
                q = fit_phase_locked_waveform(x, z, W, PHI).delta_chi2
            else:
                grid = np.linspace(3.1, 80, 1000) if label == "H1" else [W]
                q, freq = max(
                    (weighted_linear_sinusoid(x, z, w).delta_chi2, w) for w in grid
                )
                assert np.isclose(freq, W)
            rows.append(
                [
                    label,
                    source,
                    old,
                    q,
                    q - old,
                    int(abs(y - d["count"]).sum()),
                    hashlib.sha256(masses.astype("<f8").tobytes()).hexdigest(),
                ]
            )
    save(
        "scores",
        "file source historical replay difference histogram_L1 mass_f64_sha256",
        rows,
    )
    save(
        "correlations",
        "file H1 H2 G1 G2",
        [[l, *v] for l, v in zip(LABELS, np.corrcoef(vectors))],
    )
    return m, mask, d["count"]


def contrasts(x, b, t):
    """Unit-response linear weights in Pearson coordinates."""
    u = (x - x.min()) / np.ptp(x)
    knots = np.r_[[0.0] * 4, np.arange(1, 13) / 13, [1.0] * 4]
    bases = {f"D{k}": np.polynomial.chebyshev.chebvander(2 * u - 1, k) for k in (7, 12)}
    bases["S16"] = BSpline.design_matrix(u, knots, 3).toarray()
    for name, basis in bases.items():
        X = np.column_stack([np.ones(len(t)), np.sqrt(b)[:, None] * basis])
        for side in [False, True]:
            keep = abs(t) < 0.5 if side else np.ones(len(t), bool)
            # Regress both template and counts on the same restricted rows.
            if np.linalg.matrix_rank(X[keep]) < X.shape[1]:
                raise ValueError("singular design")
            fit = np.linalg.pinv(X[keep])
            r = t - X @ (fit @ t[keep])
            w = r.copy()
            w[keep] -= (r @ X) @ fit
            w /= w @ t
            np.testing.assert_allclose(w @ X, 0, atol=1e-6)
            yield name + ("_nodes" if side else ""), w


def blind_score(counts, m, mask, scale, t, weights):
    # No generator, injection label or true mean is available to this function.
    z = (counts[:, mask] - scale**2) / scale
    linear = z @ weights.T
    a = t - t.mean()
    hist = []
    for y in counts:
        b = background(m, y)[mask]
        if b.min() < 5:
            raise ValueError("analysis mask changed")
        hist.append(((y[mask] - b) / np.sqrt(b)) @ a / (a @ a))
    return np.column_stack([hist, linear])


def main():
    m, mask, y = replay()
    b = background(m, y)[mask]
    t = np.cos(W * np.log(m[mask]) - PHI)
    linear = dict(contrasts(np.log(m[mask]), b, t))
    weights = np.array(list(linear.values()))
    names = ["historical", *linear]
    obs = blind_score(y[None], m, mask, np.sqrt(b), t, weights)[0]
    info = (t - t.mean()) @ (t - t.mean())
    save(
        "projection",
        "method amplitude SE_white info_fraction",
        [
            [k, a, np.linalg.norm(w), 1 / (info * (w @ w))]
            for k, a, w in zip(linear, obs[1:], weights)
        ],
    )
    means = np.load(BASE.parent / "attacks/background_means.npz")
    rng = np.random.default_rng(20261221)
    keys = [(f, a) for f in FAMILIES for a in (0, 0.5, 1)]
    key = rng.permutation(np.repeat(np.arange(len(keys)), N))
    mu = np.array([means["G2__" + f] for f, a in keys])
    mu[:, mask] += np.array([a for f, a in keys])[:, None] * np.sqrt(b) * t
    assert mu.min() > 0
    scores = blind_score(rng.poisson(mu[key]), m, mask, np.sqrt(b), t, weights)
    np.savetxt(
        OUT / "blind.csv",
        scores,
        delimiter=",",
        header=",".join(names),
        comments="",
        fmt="%.12g",
    )
    save("truth", "key", [[i] for i in key])
    grouped = scores[np.argsort(key, kind="stable")].reshape(len(keys), N, -1)
    # Calibrate on first half of zeros, evaluate on disjoint second halves.
    null = grouped[::3, : N // 2]
    cutoff = np.quantile(null, 0.95, axis=1, method="higher")
    lo, hi = np.quantile(null, [0.025, 0.975], axis=1)
    rows, tails = [], []
    for i, (family, a) in enumerate(keys):
        vals = grouped[i, N // 2 :]
        zero = grouped[i - i % 3, N // 2 :]
        for j, name in enumerate(names):
            v = vals[:, j]
            covered = (v - a >= lo[:, j].min()) & (v - a <= hi[:, j].max())
            rows.append(
                [
                    family,
                    a,
                    name,
                    v.mean(),
                    v.mean() - a,
                    (v - zero[:, j]).mean() / a if a else "",
                    (v > cutoff[0, j]).mean(),
                    (v > cutoff[:, j].max()).mean(),
                    covered.mean(),
                    v.std(ddof=1),
                ]
            )
            if not a:
                k = int((grouped[i, :, j] >= obs[j]).sum()) if obs[j] > 0 else N
                p = (k + 1) / (N + 1)
                tails.append(
                    [
                        family,
                        name,
                        obs[j],
                        k,
                        p,
                        norm.isf(p),
                        beta.ppf(0.95, k + 1, N - k) if k < N else 1,
                    ]
                )
    save(
        "recovery",
        "family A method mean bias response rate_D7 rate_envelope coverage95 sd",
        rows,
    )
    save("tails", "family method observed exceedances p_plus Z upper95", tails)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    for ax, col, title in zip(
        axes, [6, 7], ["Degree-7 threshold", "Worst of four thresholds"]
    ):
        for f in FAMILIES:
            r = [v for v in rows if v[0] == f and v[2] == "historical"]
            ax.plot([v[1] for v in r], [v[col] for v in r], "o-", label=f)
        ax.axhline(0.05, color="gray", ls=":")
        ax.set(
            title=title,
            xlabel="Injected amplitude",
            ylabel="Rejection fraction",
            ylim=(-0.03, 1.04),
        )
    axes[1].legend(fontsize=8)
    fig.savefig(OUT / "power.png", dpi=155)


if __name__ == "__main__":
    main()
