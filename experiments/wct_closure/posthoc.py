"""After the frozen evaluation: where in mass does the simulation follow the data?  python posthoc.py   (about 30 s, descriptive only)"""
import json

import numpy as np

import simulated as s
from collective import G, U, pipeline
from spectra import residual


def wave(h, lo, hi):
    """Cosine and sine part of the same residual, scored between lo and hi only"""
    x, r, B, k = residual(s.CENTERS, h)
    w, u = np.sqrt(B[k]), (np.exp(x) > lo) & (np.exp(x) < hi)
    return np.linalg.lstsq((np.c_[G[k], U[k], np.ones(k.sum())] * w[:, None])[u], r[u], rcond=None)[0][:2]


def main():
    z, meta = dict(np.load(s.OUT / "histograms.npz")), json.loads((s.OUT / "inputs.json").read_text())
    s.DY10 = (18610. / meta["dy_events"]["dy10"]) / (6077.22 / meta["dy_events"]["dy50"])
    rng, out = np.random.default_rng(5), {}
    for c in s.CHANNELS:
        h, v = (z[f"qcd_{c}"], z[f"qcd_{c}_2"]) if c != "os" else s.cocktail(z)
        n = h.sum() ** 2 / v.sum()
        H, D = h * n / h.sum(), z[f"data_{c}"]
        thin = D.sum(0) / D.sum() * n
        toys = [rng.poisson(thin).astype(float) for _ in range(200)]
        out[c] = dict(best_k_simulation=pipeline(H)[0]["best_k"], best_k_data_at_same_statistics=np.percentile([pipeline(t)[0]["best_k"] for t in toys], [16, 50, 84]).tolist())
        for name, lo, hi in (("below_9", 2, 8.5), ("from_12_to_75", 11.5, 75)):
            a, d, t = wave(H, lo, hi), np.median([wave(x, lo, hi) for x in D], 0), np.array([wave(x, lo, hi) for x in toys])
            out[c][name] = dict(simulation=a.tolist(), data=d.tolist(), spread=t.std(0).tolist())
        print(c, json.dumps(out[c]))
    (s.OUT / "posthoc.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
