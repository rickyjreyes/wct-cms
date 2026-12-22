"""Historical event trigger audit. Never impute a missing branch."""

from study import (
    D,
    BASE,
    L,
    ak,
    np,
    plt,
    edges,
    x,
    wave,
    bounds,
    save,
    pairs,
    Path,
    golden_mask,
    load_golden_json,
    invariant_mass_from_pairs,
)
from scipy.stats import norm

iso = "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL"
common = [iso, iso + "_DZ"]
proxy = common + ["HLT_DoubleMu0"]


def audit():
    cert = load_golden_json(str(next(Path("data/cert/14221").glob("*.txt"))))
    seen = set()
    rows = []
    summary = []
    fig, axes = plt.subplots(
        2, 2, figsize=(10, 6), layout="constrained", sharex=True, sharey=True
    )
    for label, ax in zip(L, axes.flat):
        a = ak.from_parquet("/tmp/cms_" + label + ".ak")
        a = a[golden_mask(ak.to_numpy(a.run), ak.to_numpy(a.luminosityBlock), cert)]
        keys = set(
            zip(*[ak.to_numpy(a[k]) for k in ["run", "luminosityBlock", "event"]])
        )
        assert len(keys) == len(a) and keys.isdisjoint(seen)
        seen.update(keys)
        d = np.genfromtxt(BASE / label / "spectrum.csv", delimiter=",", names=True)
        mask = d["analysis_mask"] == 1
        b = d["background"][mask]
        w, _ = bounds(b, wave(x[mask]))
        p, ids = pairs(a)
        m = ak.to_numpy(invariant_mass_from_pairs(p)).astype(float)
        os = ak.to_numpy(p.a.charge * p.b.charge < 0)
        np.testing.assert_array_equal(np.histogram(m[os], edges)[0], d["count"])
        i = np.searchsorted(edges, m, side="right") - 1
        ok = os & (i >= 0) & (i < 350) & mask[i.clip(0, 349)]
        m = m[ok]
        ids = ids[ok]

        def bit(k):
            return ak.to_numpy(a[k])[ids]

        paths = [k for k in a.fields if k.startswith("HLT_")]
        for k in sorted(set(paths + proxy)):
            rows.append([label, k, int(bit(k).sum()) if k in paths else "absent"])

        def union(ks):
            return np.logical_or.reduce([bit(k) for k in ks])

        sel = union(common)
        h = np.histogram(m, edges)[0][mask]
        h1 = np.histogram(m[sel], edges)[0][mask]
        frac = h1.sum() / h.sum()
        q = w / np.sqrt(b)
        # Split the total residual by observed within-bin shares. This is descriptive.
        contrib = q * (h - b)
        assert np.all(h > 0)
        part = contrib @ (h1 / h)
        cos = wave(np.log(m))

        def influence(g):
            return (
                np.bincount(ids[g], cos[g] - cos[g].mean(), minlength=len(a)) / g.sum()
            )

        diff = cos[sel].mean() - cos[~sel].mean()
        se = np.linalg.norm(influence(sel) - influence(~sel))
        summary.append(
            [
                label,
                len(a),
                len(m),
                sel.sum(),
                frac,
                union(proxy).sum() if set(proxy) <= set(paths) else "unavailable",
                union(paths).sum(),
                part,
                contrib.sum() - part,
                diff,
                se,
                min(1.0, 8 * norm.sf(abs(diff / se))),
            ]
        )
        # Pool for display only, breaking at mask gaps.
        idx = np.flatnonzero(mask)
        for run in np.split(np.arange(len(idx)), np.flatnonzero(np.diff(idx) > 1) + 1):
            blocks = [run[j : j + 8] for j in range(0, len(run), 8)]
            ax.plot(
                [np.exp(x[idx[r]].mean()) for r in blocks],
                [h1[r].sum() / h[r].sum() for r in blocks],
                ".-",
                color="#196d78",
            )
        ax.set(title=label, xscale="log", ylim=(0, 1))
    fig.supxlabel("Dimuon mass (GeV)")
    fig.supylabel("Fraction passing either shared isolated path")
    fig.savefig(D / "trigger.png", dpi=135)
    save("path_counts", "file path accepted_OS_pairs", rows)
    save(
        "trigger",
        "file certified_events pairs iso_pairs iso_fraction proxy_pairs any_inspected_path iso_allocated_A rest_allocated_A mean_cos_difference cluster_SE adjusted_p_equal_moments",
        summary,
    )


if __name__ == "__main__":
    audit()
