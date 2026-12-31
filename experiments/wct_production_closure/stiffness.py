"""Sign of the bending stiffness B of the tension-free line. B < 0 means that a large neutral ring buckles: the thin-ring levels a_p B/(U R^4) are negative.

python stiffness.py out.json        points near the change of sign, one of them on four meshes
"""
import json
import sys
from multiprocessing import Pool

import numpy as np

from coupling_region import Tied, rest

POINTS = [(.1, .1, 200, 16.), (.1, .1, 200, 8.), (.1, .1, 300, 8.), (.1, .1, 300, 5.), (.15, .1, 200, 12.), (.2, .001, 200, 12.), (.2, .1, 200, 12.), (.2, 3., 200, 10.), (.2, 30., 240, 8.), (.25, .1, 200, 12.)]


def point(a):
    s, m2, n, L = a
    u, last = None, None
    for q in np.geomspace(.2 * (.3 / s) ** .5 + .8, 9., 30):
        t = Tied(q, s=s, m2=m2, n=n, start=u, L=L)
        u = (t.f, t.a)
        if t.T < 0:
            break
        last = q
    t, c = rest(last, q, s=s, m2=m2, n=n, L=L)
    return dict(s=s, m2=m2, mesh=n, box=L, q=t.q2 ** .5, U=t.E, K0=2 * np.pi * t.E / t.q2 ** .5, B=t.bending()["B"], sound2=c)


if __name__ == "__main__":
    with Pool(3) as p:
        r = p.map(point, POINTS, chunksize=1)
    json.dump(r, open(sys.argv[1], "w"), indent=1)
    for v in r:
        print(v)
