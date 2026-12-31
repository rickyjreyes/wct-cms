"""How heavy a ring at rest is, compared with the charged quantum of its own wave and with the energy at which the action stops being unitary.

Uses the frozen line solver tied_string.py. Free numbers of the action: s, m2 (both dimensionless) and g, plus the scale F.
  energy per turn  K0 = 2 pi U/q in F/g;   m = sqrt(m2) g F, m_V = sqrt(2) g F, wave number q g F
  M_n = n K0 F/g [1 + positive bending]  ->  M_n/(n m) = K0/(sqrt(m2) g^2),   2 M_n/(n E_U) = 2 K0/(g e_U),  E_U = e_U(s/g^2) F from vertices.reach
Admissible g: m, m_V and the wave number that build the ring all lie below E_U. floor(g_max) is then a lower bound for the two ratios at (s, m2).
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wct_observable_completion"))
from tied_string import Tied, rest  # noqa: E402

from vertices import reach  # noqa: E402

M2 = (.001, .01, .03, .1, .3, 1., 3., 10., 30.)


def line(s, m2, n=200):
    u, last, qs = None, None, np.geomspace(.2, 14., 40)
    for q in qs:
        L = 16. if q < 3 else 10.
        t = Tied(q, s=s, m2=m2, n=n, start=u, L=16.)
        u = (t.f, t.a)
        if t.T < 0:
            break
        last = q
    else:
        return None
    if last is None:
        return None
    t, c = rest(last, q, s=s, m2=m2, n=n)
    b = t.bending()
    return dict(s=s, m2=m2, q=t.q2 ** .5, U=t.E, B=b["B"], sound2=c, K0=2 * np.pi * t.E / t.q2 ** .5, shift=b["zero"], bend_low=b["least"])


def floors(r):
    top = max(r["m2"] ** .5, 2 ** .5, r["q"])
    f = lambda g: top * g - reach(r["s"] / g ** 2)
    gs = np.geomspace(.02, 30, 120)
    v = np.array([f(g) for g in gs])
    i = int(np.argmax(v > 0))
    g = brentq(f, gs[i - 1], gs[i])
    eU = reach(r["s"] / g ** 2)
    scan = gs[:i]
    return dict(g_max=g, e_U=eU, mass_over_quantum=r["K0"] / (r["m2"] ** .5 * g ** 2), pair_over_cutoff=2 * r["K0"] / (g * eU),
                pair_over_cutoff_min=float(min([2 * r["K0"] / (x * reach(r["s"] / x ** 2)) for x in scan] + [2 * r["K0"] / (g * eU)])))


if __name__ == "__main__":
    s = float(sys.argv[2])
    rows = []
    for m2 in [float(x) for x in sys.argv[3:]] or M2:
        try:
            r = line(s, m2)
        except Exception as e:                                        # recorded, not hidden
            rows.append(dict(s=s, m2=m2, failed=repr(e)))
            continue
        if r is None:
            rows.append(dict(s=s, m2=m2, failed="no zero of the tension for q in 0.2 to 14"))
            continue
        r.update(floors(r))
        rows.append(r)
        print({k: float("%.4g" % v) for k, v in r.items()}, flush=True)
    json.dump(rows, open(sys.argv[1], "w"), indent=1)
