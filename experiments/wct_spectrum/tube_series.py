"""Every coefficient of the ring operator, from the straight tube alone.   python tube_series.py CASE   (a, b or c; about 60 s)

alpha: the bending eigenvalue of the tube is (B/2S) k^4 (1 + alpha k^2 + ...). By shift and tilt symmetry it fixes the first
finite-winding correction of every out-of-plane frequency ratio of a ring:
  w_p/w_q = sqrt(p^2(p^2-1)/(q^2(q^2-1))) [1 + alpha (p^2-q^2)/(2 R^2) + O(R^-4)]."""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/wct_closure"))
from filament import Section  # noqa: E402

OUT = ROOT / "audit/2026-12-26-spectrum/theory"
KS = np.array([.03, .045, .06, .075, .09, .105, .12])


def main(case):
    t = next(x for x in json.loads((ROOT / "audit/2026-12-26-closure/theory/tubes.json").read_text()) if x["case"] == case)
    A, b, nu, q = t["A"], t["b"], t["nu"], t["q"]
    s = Section(A, b, q=q)
    v, o = s.solve(nu, s.relax(t["mu"]))
    low = lambda k: la.eigh(s.second(v, nu, k, 1), eigvals_only=True, subset_by_index=[0, 0])[0]
    zero = low(1e-6)
    y = np.array([low(k) - zero for k in KS]) / KS ** 4
    f = np.linalg.lstsq(KS[:, None] ** np.arange(-2, 7, 2), y, rcond=None)[0]

    def at(q, nu):
        s = Section(A, b, q=q)
        u, o = s.solve(nu, v)
        w, l = 1 / (1 + u * u), s.lap() @ u
        return u, o["M"], -4 * q * float(((1 + A * w) * l * u + u * u).sum()) * s.dv
    d, e = 1e-3, 1e-3
    (u1, m1, j1), (u2, m2, j2) = at(q, nu + d), at(q, nu - d)
    (_, m3, j3), (_, m4, j4) = at(q + e, nu), at(q - e, nu)
    mn, mq, jq = (m1 - m2) / 2 / d, (m3 - m4) / 2 / e, (j3 - j4) / 2 / e      # derivatives at fixed q, and at fixed nu
    gmm, gmq = 1 / mn, -mq / mn
    k = np.array([.045, .065, .085, .105])

    def bending(q, nu):
        s = Section(A, b, q=q)
        u, _ = s.solve(nu, v)
        y = [la.eigh(s.second(u, nu, x, 1), eigvals_only=True, subset_by_index=[0, 0])[0] - zero for x in k]
        return -float(u @ (s.flat[0] @ u)) * s.dv * np.linalg.solve(k[:, None] ** np.arange(2, 9, 2), y)[1]    # 2 S times the k^4 term
    Bn, Bv = (bending(q, nu + 2e-3) - bending(q, nu - 2e-3)) / 4e-3, (bending(q + 2e-3, nu) - bending(q - 2e-3, nu)) / 4e-3
    r = dict(Bm=Bn * gmm, Bq=Bv - Bn * gmm * mq, case=case, A=A, b=b, nu=nu, q=q, mu=o["M"], S=t["S"], current=at(q, nu)[2], B=2 * t["S"] * f[1], alpha=f[2] / f[1], tension=2 * t["S"] * f[0], zero=zero,
             gmm=gmm, gmq=gmq, gqq=jq + gmq ** 2 / gmm, K=q * q * jq, Sm=s.dot(u1 - u2, u1 - u2) / (2 * d * mn) ** 2, energy_per_norm=o["E"] / o["M"])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"tube_{case}.json").write_text(json.dumps(r, indent=1, default=float) + "\n")
    print(r)


if __name__ == "__main__":
    main(sys.argv[1])
