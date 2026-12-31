"""Where the bending stiffness of the tension-free line changes sign: s0(m2), so that B < 0 for s < s0.

For each m2: B at three s around the change of sign, root of the parabola through them, and one more solve at that root as a check (B there should vanish).
python stiffness_boundary.py out.json [processes]
"""
import json
import sys
from multiprocessing import Pool

import numpy as np

from coupling_region import M2
from stiffness import point

MESH = {30.: (240, 8.), 10.: (220, 10.)}


def b(s, m2, fine=1.):
    n, L = MESH.get(m2, (200, 12.))
    return point((s, m2, int(n * fine), L))


def root(ss, bs):
    k = np.polyfit(ss, bs, len(ss) - 1)
    return float(next(x.real for x in np.roots(k) if abs(x.imag) < 1e-9 and min(ss) - .05 < x.real < max(ss) + .05))


def row(m2):
    ss = (.17, .205, .24)
    v = [b(s, m2) for s in ss]
    s0 = root(ss, [x["B"] for x in v])
    c = b(s0, m2, 1.5)
    slope = float(np.polyval(np.polyder(np.polyfit(ss, [x["B"] for x in v], 2)), s0))
    return dict(m2=m2, s0=s0, B_at_s0=c["B"], shift_of_root=-c["B"] / slope, sound2=c["sound2"], q=c["q"], K0=c["K0"], points=[(x["s"], x["B"], x["sound2"]) for x in v])


if __name__ == "__main__":
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
        r = []
        for v in p.imap(row, M2, chunksize=1):
            r.append(v)
            print(v, flush=True)
            json.dump(r, open(sys.argv[1], "w"), indent=1)
