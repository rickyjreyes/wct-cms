"""Numbers for thin rings at rest in the healthy theory of tied_string.py, and what they imply for physical scales.

Units: |phi| = F in the vacuum, gauge coupling e. Lengths 1/(e F), energies F/e, one free quantum of the wave m_w = sqrt(m2) e F.
Ring of n turns: R = n/q, M = n K0 F/e with K0 = 2 pi E/q, Delta(2+)^2 = 7.2 B/(E R^4), rotor constant b = e^2/(M R^2), hbar = c = 1.
"""
import json
import sys

import numpy as np

from tied_string import rest

GRID = [(.3, .1), (1., .1), (3., .1), (1., .03), (1., .3), (1., 1.), (3., .3), (3., 1.), (10., .3), (10., 1.)]


def row(s, m2, n=260):
    lo, hi = .15, 6.
    from tied_string import Tied
    qs, u, last = np.geomspace(lo, hi, 16), None, None
    for q in qs:                                                      # bracket the zero of the tension from below
        t = Tied(q, s=s, m2=m2, n=n, start=u)
        u = (t.f, t.a)
        if t.T < 0:
            break
        last = q
    t, cl2 = rest(last, q, s=s, m2=m2, n=n)
    b = t.bending()
    q = t.q2 ** .5
    K0 = 2 * np.pi * t.E / q
    return dict(s=s, m2=m2, q=q, E=t.E, B=b["B"], cL2=cl2, K0=K0, shift=b["zero"], bend_low=b["least"],
                mass_per_turn_over_quantum=K0 / m2 ** .5,             # times 1/e^2
                gap_over_quantum=float(np.sqrt(7.2 * b["B"] / t.E) * q ** 2 / m2 ** .5),    # times 1/n^2
                rotor_over_gap=float(q ** 2 / K0 / (np.sqrt(7.2 * b["B"] / t.E) * q ** 2)),  # times e^2/n
                quanta_per_turn=K0 / q)                               # E/(q) in units 1/e^2: number of field quanta of wavenumber q


if __name__ == "__main__":
    i = int(sys.argv[1])
    r = row(*GRID[i])
    print(json.dumps(r))
