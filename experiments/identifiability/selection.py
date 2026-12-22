"""Restricted historical replay on pseudo-data only. Fixed observed target."""

import numpy as np
from run import BASE, LABELS, FAMILIES, W, PHI, background, save


def scan(x):
    phase = x[:, None] * np.linspace(3.1, 80, 1000)
    design = np.stack([np.cos(phase), np.sin(phase)], axis=2)
    design -= design.mean(axis=0)
    basis = np.linalg.qr(design.transpose(1, 0, 2))[0]
    return basis.transpose(1, 0, 2).reshape(len(x), -1)


def main():
    rng = np.random.default_rng(20261222)
    means = np.load(BASE.parent / "attacks/background_means.npz")
    d = np.genfromtxt(BASE / "G2/spectrum.csv", delimiter=",", names=True)
    m = d["mass_center"]
    mask = d["analysis_mask"].astype(bool)
    x = np.log(m[mask])
    basis = scan(x)
    grid = np.linspace(3.1, 80, 1000)
    rows = []
    for f in FAMILIES:
        for tau in (0.0, 0.25):
            for i in range(500):
                # Illustrative shared acceptance variation in Pearson units.
                common = rng.normal(0, tau) * np.cos(W * np.log(m) - PHI)
                z = []
                for label in LABELS:
                    mu = means[label + "__" + f]
                    y = rng.poisson(mu + np.sqrt(mu) * common)
                    b = background(m, y)[mask]
                    assert b.min() >= 5
                    r = (y[mask] - b) / np.sqrt(b)
                    z.append(r - r.mean())
                q = ((z[0] @ basis).reshape(-1, 2) ** 2).sum(axis=1)
                w = grid[q.argmax()]
                X = np.column_stack([np.ones(len(x)), np.cos(w * x), np.sin(w * x)])
                _, a, b = np.linalg.lstsq(X, np.array(z[1:3]).T, rcond=None)[0]
                phi = np.angle(np.exp(1j * np.arctan2(b, a)).sum())
                t = np.cos(w * x - phi)
                t -= t.mean()
                locked = max(0, z[3] @ t) ** 2 / (t @ t)
                rows.append([f, tau, i, q.max(), w, phi, locked])
    save("selection", "family tau trial H1_max omega phase G2_positive_Q", rows)
    summary = []
    for f in FAMILIES:
        for tau in (0.0, 0.25):
            block = [v for v in rows if v[:2] == [f, tau]]
            k = sum(v[-1] >= 126.27500073555109 for v in block)
            h = sum(v[3] >= 75.76117129878673 for v in block)
            summary.append([f, tau, h, (h + 1) / 501, k, (k + 1) / 501])
    save("selection_summary", "family tau H1_hits H1_p G2_hits G2_p", summary)


if __name__ == "__main__":
    main()
