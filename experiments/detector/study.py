"""Frozen template. Conditional event summaries, no fitted signal search."""

import csv
from pathlib import Path
import awkward as ak
import numpy as np
from scipy.optimize import minimize_scalar, linprog
from scipy.stats import norm
from scipy.linalg import block_diag
import matplotlib.pyplot as plt
from cms_wct.cmsio import invariant_mass_from_pairs, golden_mask, load_golden_json

D = Path(__file__).parent
BASE = Path("audit/2026-09-06/baseline")
L = ["H1", "H2", "G1", "G2"]
k = 7.025825825825827
phi = -0.2313916852932179
edges = np.geomspace(2, 120, 351)
x = np.log(np.sqrt(edges[:-1] * edges[1:]))
dx = x[1] - x[0]


def wave(z):
    return np.cos(k * z - phi)


def save(name, head, rows):
    with (D / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head.split())
        w.writerows(rows)


def pairs(a, mc=False):
    names = ["pt", "eta", "phi", "mass", "charge", "tightId"]
    if mc:
        names += ["genPartIdx", "genPartFlav"]
    u = ak.zip({v: a["Muon_" + v] for v in names})
    u = u[(u.pt >= 4) & (abs(u.eta) <= 2.4) & u.tightId]
    p = ak.combinations(u, 2, fields=["a", "b"])
    ids = ak.broadcast_arrays(np.arange(len(a)), p.a.pt)[0]
    return ak.flatten(p), ak.to_numpy(ak.flatten(ids))


def bounds(b, t):
    v = t - t.mean()
    w = v / (v @ v)
    c = w * np.sqrt(b)

    # Finite-grid curvature bound uses actual retained coordinates in caller.
    return w, c


def curvature(z, c):
    # Remove affine nullspace by defining the error relative to its endpoint chord.
    u = (z - z[0]) / (z[-1] - z[0])
    a = c.copy()
    a[0] -= c @ (1 - u)
    a[-1] -= c @ u
    kernel = np.maximum(z[:, None] - z[None, :], 0).T @ a
    h = np.diff(z)
    l, r = kernel[:-1], kernel[1:]
    return np.sqrt(np.sum(h * (l * l + l * r + r * r) / 3))


def covariance(scores):
    centered = scores - scores.mean(axis=0)
    n = len(scores)
    return centered.T @ centered * n / (n - 1)


def profile(y, V, s, X):
    # Profile arbitrary linear nuisance including singular designs.
    R = np.linalg.cholesky(V)
    a, b, C = [np.linalg.solve(R, v) for v in (y, s, X)]
    P = np.eye(len(y)) - C @ np.linalg.pinv(C)
    r = P @ b
    if np.linalg.norm(r) < 1e-10 * np.linalg.norm(b):
        return None
    return (r @ a) / (r @ r), 1 / np.linalg.norm(r)


def main():
    cert = load_golden_json(str(next(Path("data/cert/14221").glob("*.txt"))))
    results = []
    diag = []
    vec = []
    cov = []
    curves = []
    control = []
    rates = []
    shapes = []
    for label in L:
        d = np.genfromtxt(BASE / label / "spectrum.csv", delimiter=",", names=True)
        mask = d["analysis_mask"] == 1
        b = d["background"][mask]
        t = wave(x[mask])
        w, c = bounds(b, t)
        a = ak.from_parquet("/tmp/cms_" + label + ".ak")
        a = a[golden_mask(ak.to_numpy(a.run), ak.to_numpy(a.luminosityBlock), cert)]
        p, ids = pairs(a)
        m = ak.to_numpy(invariant_mass_from_pairs(p)).astype(float)
        os = ak.to_numpy(p.a.charge * p.b.charge < 0)
        np.testing.assert_array_equal(np.histogram(m[os], edges)[0], d["count"])
        i = np.searchsorted(edges, m, side="right") - 1
        ok = (i >= 0) & (i < 350) & mask[i.clip(0, 349)]
        pt = ak.to_numpy(np.minimum(p.a.pt, p.b.pt))
        eta = ak.to_numpy(np.maximum(abs(p.a.eta), abs(p.b.eta)))
        z = np.log(m[ok])
        groups = [
            os,
            ~os,
            os & (pt < 15),
            os & (pt >= 15),
            os & (eta < 1.2),
            os & (eta >= 1.2),
        ]
        names = ["OS", "SS", "low", "high", "barrel", "outer"]
        A = w @ ((d["count"][mask] - b) / np.sqrt(b))
        shapes.append(np.zeros(len(mask)))
        shapes[-1][mask] = c
        rho = A / np.sum(abs(c))
        K = curvature(x[mask], c)
        results.append(
            [
                label,
                A,
                np.sum(abs(c)),
                rho,
                K,
                A / K,
                A / np.linalg.norm(c),
                np.max(A * abs(t) / np.sqrt(b)),
                np.mean(pt[ok & os] < 15),
            ]
        )
        raw = np.zeros((len(a), len(names)))
        for j, (name, g) in enumerate(zip(names, groups)):
            sel = ok & g
            h = np.histogram(m[sel], edges)[0][mask]
            moments = wave(np.log(m[sel]))
            raw[:, j] = np.bincount(
                ids[sel], moments - moments.mean(), minlength=len(a)
            ) / len(moments)
            diag.append(
                [label, name, len(moments), moments.mean(), np.linalg.norm(raw[:, j])]
            )
            if j < 2:
                control.append(
                    np.bincount(
                        ids[sel],
                        weights=(w / np.sqrt(b))[
                            np.searchsorted(np.flatnonzero(mask), i[sel])
                        ],
                        minlength=len(a),
                    )
                )
                vec.append(w @ (h / np.sqrt(b)) - (w @ np.sqrt(b) if j == 0 else 0))
        cov.append(covariance(np.column_stack(control[-2:])))
        for j in (0, 2, 4):
            rates.append(
                [
                    label,
                    names[j],
                    names[j + 1],
                    diag[-6 + j][3] - diag[-5 + j][3],
                    np.linalg.norm(raw[:, j] - raw[:, j + 1]),
                ]
            )
        # Conditional point-process likelihood, piecewise constant baseline per log bin.
        # Profile total event yield by normalizing the intensity.
        ix = np.searchsorted(np.flatnonzero(mask), i[ok & os])
        u = wave(z[os[ok]]) / np.sqrt(b[ix])
        avg = (np.sqrt(b) @ t) * np.sinc(k * dx / (2 * np.pi)) / b.sum()

        def loss(A):
            return len(u) * np.log1p(A * avg) - np.log1p(A * u).sum()

        grid = np.linspace(0, 2, 101)
        curves.append([loss(v) for v in grid])
        results[-1].append(minimize_scalar(loss, bounds=(0, 2), method="bounded").x)
    save(
        "bounds",
        "file A L1 rho_min H2_factor H2_min L2_min aligned_max_fraction below15 unbinned_A",
        results,
    )
    save("moments", "file group pairs mean_cos cluster_SE", diag)
    save(
        "contrasts",
        "file first second difference cluster_SE adjusted_p_equal_moments",
        [r + [min(1.0, 24 * norm.sf(abs(r[-2] / r[-1])))] for r in rates],
    )
    V = block_diag(*cov)
    save(
        "covariance",
        "sample " + " ".join(l + q for l in L for q in ["OS", "SS"]),
        [
            [name, *row]
            for name, row in zip([l + q for l in L for q in ["OS", "SS"]], V)
        ],
    )
    y = np.array(vec)
    s = np.tile([1.0, 0], 4)
    freeSS = np.eye(8)[:, 1::2]
    cases = {
        "known_OS": freeSS,
        "shared_OS_error": np.column_stack([freeSS, s]),
        "free_file_errors": np.eye(8),
    }
    for h in (0.5, 1.0, 2.0):
        X = freeSS.copy()
        X[::2] = h * np.eye(4)
        cases[f"assumed_transfer_{h}"] = X
    out = []
    for name, X in cases.items():
        r = profile(y, V, s, X)
        out.append([name, *(["unidentified", "unbounded"] if r is None else r)])
    for tau in (0.05, 0.1, 0.2, 0.5):
        out.append(
            [
                f"shared_error_sd_{tau}",
                *profile(y, V + tau**2 * np.outer(s, s), s, freeSS),
            ]
        )
    C = np.array(shapes)
    n = C.shape[1]
    a = y[::2]
    budget = []
    for z0 in (0.0, norm.isf(0.05 / 8)):
        tol = z0 * np.sqrt(V.diagonal()[::2])
        # Shared fractional distortion. Last variable is the infinity norm.
        F = np.r_[np.eye(n), -np.eye(n)]
        H = np.r_[C, -C]
        sol = linprog(
            np.r_[np.zeros(n), 1.0],
            np.vstack([np.c_[F, -np.ones(2 * n)], np.c_[H, np.zeros(8)]]),
            np.r_[np.zeros(2 * n), a + tol, -a + tol],
            bounds=[(-1, None)] * n + [(0, None)],
        )
        budget.append([z0, sol.fun if sol.success else sol.message])
        if sol.success:
            assert np.all(abs(C @ sol.x[:-1] - a) <= tol + 1e-6)
    save("shared", "tolerance_SE rho_min", budget)
    save("joint", "model A conditional_SE", out)
    save("scores", "file OS SS", [[l, *v] for l, v in zip(L, y.reshape(4, 2))])
    save(
        "likelihood",
        "A H1 H2 G1 G2 sum",
        [[v, *r, sum(r)] for v, r in zip(grid, np.array(curves).T)],
    )
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    axes[0].bar(L, [100 * r[3] for r in results], color="#22757c")
    axes[0].set(
        ylabel="Minimum uniform error budget (%)", title="Fixed-reference projection"
    )
    for l, r in zip(L, curves):
        axes[1].plot(grid, np.array(r) - min(r), label=l)
    axes[1].set(
        title="Conditional unbinned fits",
        xlabel="Amplitude (Pearson units)",
        ylabel="Loss above minimum",
    )
    axes[1].legend()
    fig.savefig(D / "sensitivity.png", dpi=150)


if __name__ == "__main__":
    main()
