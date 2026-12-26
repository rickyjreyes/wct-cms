"""Post hoc: is there a wave in the opposite-sign / same-sign ratio of the non-isolated pairs?  n_OS = n_SS exp(P_d) [1 + e_c g_c + e_s g_s]
Thresholds, acceptance and trigger mixture are nearly common to both charges; a wave confined to opposite-sign pairs is not."""
from __future__ import annotations

import json

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.stats import chi2

from constrained import CENTERS, RANGE, X, load, wave
from posthoc import LABELS
from study import AUDIT, DEV


def ratio(os_, ss, degree, use=RANGE, waves=wave()):
    a, b, x = os_[use].astype(float), ss[use].astype(float), X[use]
    y = np.log(a / b) + 0.5 / a - 0.5 / b  # small-count correction
    s = np.sqrt(1 / a + 1 / b)
    P = chebvander(2 * (x - x[0]) / (x[-1] - x[0]) - 1, degree)
    out = dict(degree=degree)
    for name, G in (("none", []), ("locked", waves[:1]), ("free", waves)):
        A = np.c_[P, np.array([g[use] for g in G]).T.reshape(len(x), -1)] / s[:, None]
        c = np.linalg.lstsq(A, y / s, rcond=None)[0]
        q = float(np.sum((y / s - A @ c) ** 2))
        out[name] = dict(chi2=q, ndf=len(x) - A.shape[1], p=float(chi2.sf(q, len(x) - A.shape[1])), amplitudes=c[degree + 1:].tolist(), errors=np.sqrt(np.diag(np.linalg.inv(A.T @ A)))[degree + 1:].tolist())
    return out


def main():
    files = [AUDIT / f"histograms/mass/{l}.npz" for l in DEV] + [AUDIT / f"prospective/mass/{l}.npz" for l in LABELS]
    M = [load(f) for f in files]
    s = lambda k: sum(z[k] for z in M)
    low = RANGE & (CENTERS < 60)
    out = {}
    for name, a, b, use in (("anti-isolated, plateau triggers, 12-120", s("anti_os"), s("anti_ss"), RANGE), ("anti-isolated, plateau triggers, 12-60", s("anti_os"), s("anti_ss"), low),
                            ("historical selection minus isolated, 12-60", s("all_os") - s("iso_os"), s("all_ss") - s("iso_ss"), low)):
        out[name] = dict(pairs_os=int(a[use].sum()), pairs_ss=int(b[use].sum()), fits=[ratio(a, b, d, use) for d in (1, 2, 3, 4)])
    (AUDIT / "prospective/nonisolated.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


if __name__ == "__main__":
    for k, v in main().items():
        print(k, v["pairs_os"], v["pairs_ss"])
        for f in v["fits"]:
            print("  d", f["degree"], "chi2 %.0f/%d p=%.1e" % (f["none"]["chi2"], f["none"]["ndf"], f["none"]["p"]), "locked %.1f±%.1f%%" % (100 * f["locked"]["amplitudes"][0], 100 * f["locked"]["errors"][0]), "quad %.1f±%.1f%%" % (100 * f["free"]["amplitudes"][1], 100 * f["free"]["errors"][1]))
