"""Forward-simulated components. No arbitrary relative normalization."""

import json
from study import (
    ak,
    np,
    BASE,
    D,
    save,
    pairs,
    invariant_mass_from_pairs,
    edges,
    wave,
    plt,
)

records = [35631, 35669, 63164, 63174]


def main():
    d = np.genfromtxt(BASE / "G2/spectrum.csv", delimiter=",", names=True)
    mask = d["analysis_mask"].astype(bool)
    table = []
    bins = []
    migration = []
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
    for ax, rec in zip(axes.flat, records):
        meta = json.load(open(f"/tmp/{rec}.json"))["metadata"]
        f = meta["_file_indices"][0]["files"][0]
        a = ak.from_parquet(f"/tmp/mc{rec}.ak")
        p, ids = pairs(a, True)
        m = ak.to_numpy(invariant_mass_from_pairs(p)).astype(float)
        os = ak.to_numpy(p.a.charge * p.b.charge < 0)
        i = np.searchsorted(edges, m, side="right") - 1
        good = os & (i >= 0) & (i < 350) & mask[i.clip(0, 349)]
        hlt = np.logical_or.reduce(
            [ak.to_numpy(a[k]) for k in a.fields if k.startswith("HLT_")]
        )[ids]
        wt = ak.to_numpy(a.genWeight)[ids].astype(float)
        match = ak.to_numpy(
            (p.a.genPartIdx >= 0)
            & (p.b.genPartIdx >= 0)
            & (p.a.genPartIdx != p.b.genPartIdx)
        )
        heavy = np.isin(ak.to_numpy(p.a.genPartFlav), [4, 5]) | np.isin(
            ak.to_numpy(p.b.genPartFlav), [4, 5]
        )
        unmatched = ak.to_numpy((p.a.genPartIdx < 0) | (p.b.genPartIdx < 0))
        gen = ak.zip({s: a["GenPart_" + s] for s in ["pt", "eta", "phi", "mass"]})
        ix = ids[match]
        g = gen[ix]
        gm = np.full(len(m), np.nan)
        gm[match] = ak.to_numpy(
            invariant_mass_from_pairs(
                ak.zip(
                    {
                        "a": g[ak.local_index(g, axis=0), p.a.genPartIdx[match]],
                        "b": g[ak.local_index(g, axis=0), p.b.genPartIdx[match]],
                    }
                )
            )
        )
        ok = good & match & (gm > 0)
        for j, l in zip(
            *np.unique(
                np.stack([np.searchsorted(edges, gm[ok]) - 1, i[ok]], axis=1),
                axis=0,
                return_counts=True,
            )
        ):
            migration.append([rec, *j, l])
        for name, sel in [
            ("OS", good),
            ("HLT", good & hlt),
            ("heavy", good & heavy),
            ("unmatched", good & unmatched),
            ("matched", ok),
        ]:
            n = sel.sum()
            v = wt[sel]
            h = np.histogram(m[sel], edges, weights=v)[0]
            bins.extend([[rec, name, j, h[j]] for j in np.flatnonzero(mask)])
            mom = np.average(wave(np.log(m[sel])), weights=v) if v.sum() else ""
            shift = (
                np.median(abs(np.log(m[ok] / gm[ok])))
                if name == "matched" and n
                else ""
            )
            table.append([rec, f["filename"], len(a), name, n, v.sum(), mom, shift])
            if name in ("OS", "HLT"):
                ax.stairs(np.where(mask, h, np.nan), edges, label=name)
        ax.set(
            title=f"{rec}   {meta['title'].split('/')[1].split('_Tune')[0]}",
            xscale="log",
            xlabel="Reconstructed mass (GeV)",
            ylabel="Sum of generator weights",
        )
        ax.legend()
    save(
        "components",
        "record file events selection pairs sumw cosine median_abs_dlogm",
        table,
    )
    save("templates", "record selection bin sumw", bins)
    save("migration", "record gen_bin reco_bin count", migration)
    fig.savefig(D / "components.png", dpi=145)


if __name__ == "__main__":
    main()
