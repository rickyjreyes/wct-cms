"""In-plane modes with a net current: the four-field operator against the full second variation.   python current_check.py P   (P = 2 or 3; about 40 s each)"""
import json
import sys

import numpy as np

import collective_operator as co
from tube_series import OUT
from filament import frequencies, ring                                 # path set by tube_series


def main(p, n=40):
    c = json.loads((OUT / "tube_a.json").read_text())
    s, v, o = ring(4., .1, n, 998., 11.166)
    H = s.second(v, o["nu"], p, 0)
    rows = []
    for G in (0., .02, .1, .5):
        w = np.sort(frequencies(H, G, k=6)[0].real)
        t = co.modes(c, o["R"], p, G)[0]
        pick = lambda x: sorted(sorted(np.real(x), key=abs)[:4])
        rows.append(dict(G=G, full=pick(w), operator=pick(t), imaginary=float(abs(t.imag).max())))
        print(p, G, np.round(rows[-1]["full"], 5), np.round(rows[-1]["operator"], 5))
    (OUT / f"current_in_plane_{p}.json").write_text(json.dumps(dict(n=n, R=o["R"], p=p, rows=rows), indent=1, default=float) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
