"""coupled_ring.py (frozen) with one repair, Amendment 1 of Protocol G: the disc between the axis and the first node was missing from the lattice curl.

Without it the circulation 2 pi r0 a_phi(r0) of either gauge field round the axis costs nothing, so photon flux can thread the ring for free and unwind it. The
hidden field does not notice (it is massive in the vacuum on the axis); the photon does, and the static solution with charge never converged. Only sector p = 0 has
such a circulation. The face adds B_z = 2 a_phi(r0)/r0 over the area pi r0^2; gauge changes with p = 0 have no a_phi, so invariance is kept.
Nothing else is changed; every prediction and tolerance stays as frozen.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp

import coupled_ring as frozen


class Repaired(frozen.Coupled):
    def curl(self, p, par):
        C, w, G, v = super().curl(p, par)
        if p == 0:
            nz, r0 = self.sh[1], self.r[0]
            row = sp.csr_matrix((np.full(nz, 2 / r0), (np.arange(nz), self.N + np.arange(nz))), shape=(nz, C.shape[1]))
            C, w = sp.vstack([C, row], format="csr"), np.r_[w, 2 * np.pi * r0 ** 2 * self.cz]      # both half spaces
        return C, w, G, v


def main(*a, **k):
    old, frozen.Coupled = frozen.Coupled, Repaired
    try:
        r = frozen.main(*a, **k)
    finally:
        frozen.Coupled = old
    r["axis_face"] = True
    json.dump(r, open(a[0], "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), *(float(v) for v in sys.argv[5:7]), *sys.argv[7:8], *(float(v) for v in sys.argv[8:]))
    print({k: v for k, v in r.items() if k != "rows"})
    for w in r["rows"]:
        print(w["level"], ["%.5e" % v for v in w["omega2"]], "thin", w["thin"], "gauss %.1e leak %.1e herm %.0e" % (w["gauss"][0], w["gauge_leak"], w["hermitian"]))
