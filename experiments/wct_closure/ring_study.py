"""Every number of the closure derivation.  python ring_study.py JOB [JOB ...] writes JOB.json; python ring_study.py list names the jobs.
No measured particle property enters. The couplings are examples from the region where the theory confines, not fits."""
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la

from filament import Section, bulk, frequencies, ring, tube

OUT = Path(__file__).resolve().parents[2] / "audit/2026-12-26-closure/theory"
CASES = dict(a=(4., .1, 998., 11.166), b=(1., .1, 509., 8.382), c=(4., .1, 1150., 10.908))      # A, b, norm per turn, length per turn


def low(H, k=1):
    return la.eigh(H, eigvals_only=True, subset_by_index=[0, k - 1]).tolist()


def one(case, n, turn=None, lmax=5):
    """Second variation of one ring, split by the mode number l and by polarization. The l = 1 out-of-plane value is a tilt and
    must vanish; what is left of it measures the error of the finite section and is subtracted as `tilt`."""
    A, b, m, lam = CASES[case]
    s, v, o = ring(A, b, n, turn or m, lam)
    odd = [low(s.second(v, o["nu"], l, 1))[0] for l in range(1, lmax + 1)]
    even = [low(s.second(v, o["nu"], l, 0), 2) for l in range(1, lmax + 1)]
    f = [low(s.real(v, o["nu"]))[0]] + [e[1] for e in even]
    return dict(case=case, A=A, b=b, turn=turn or m, **o, tilt=odd[0], out=[x - odd[0] for x in odd[1:]], bend=[e[0] for e in even[1:]], shift=even[0][0], stretch=f)


def rings(case, ns): return lambda: [one(case, n) for n in ns]


def tubes():
    """Coefficients at the multiplier that the rings of each family tend to."""
    out = []
    for c, nu, q, mu in (("a", -.3726, .5626, 90.), ("b", -.6502, .7496, 61.), ("c", -.3627, .576, 105.)):
        out.append(dict(case=c, **tube(CASES[c][0], CASES[c][1], nu, q, mu)))
    return out


def current(n, Gs):
    """Out-of-plane modes when the ring carries a conserved charge: tau w^2 + G w sigma3 = H, with tau = 1."""
    def f():
        s, v, o = ring(*CASES["a"][:2], n, *CASES["a"][2:])
        H = {l: s.second(v, o["nu"], l, 1) for l in (2, 3)}
        tilt = low(s.second(v, o["nu"], 1, 1))[0]
        for l in H:
            H[l][np.diag_indices_from(H[l])] -= tilt
        out = []
        for G in Gs:
            w = [np.sort(frequencies(H[l], G, k=4)[0].real[:2]).tolist() for l in H]
            im = max(float(abs(frequencies(H[l], G, k=4)[0].imag[:2]).max()) for l in H)
            out.append(dict(G=G, l2=w[0], l3=w[1], imaginary=im))
        return dict(n=n, R=o["R"], mu=o["M"] / (2 * np.pi * o["R"]), q=n * o["curvature"], rows=out)
    return f


def neutral():
    """At zero charge the multiplier is fixed by the vacuum mass, nu = -m0^2, so the norm is no longer free."""
    out = [one("a", 20, turn=m, lmax=3) for m in (950., 998., 1060., 1150.)]
    return dict(rings=[{k: r[k] for k in ("turn", "nu", "E", "M", "R", "out", "bend", "stretch", "tilt")} for r in out], bulk=bulk(4., .1))


def crosscheck():
    """n = 12 against the independent finite-difference code of LHC PR 14 (first-order time law)."""
    A, b, m, lam = CASES["a"]
    s, v, o = ring(A, b, 12, m, lam)
    out = {}
    for l in (2, 3):
        w = []
        for odd in (0, 1):
            w += [dict(w=float(x.real), odd=odd) for x in frequencies(s.second(v, o["nu"], l, odd), 1., tau=1e-9, k=4)[0]]
        out[str(l)] = sorted(w, key=lambda r: abs(r["w"]))[:4]
    return dict(e=o["E"] / o["M"], R=o["R"], modes=out)


def resolution():
    """The n = 20 ring on three grids and two section sizes."""
    out = []
    for h, half in ((.9, 21.), (.8, 21.), (.7, 21.), (.8, 23.)):
        s, v, o = ring(*CASES["a"][:2], 20, *CASES["a"][2:], h=h, half=half)
        t, a, c = (low(s.second(v, o["nu"], l, 1))[0] for l in (1, 2, 3))
        out.append(dict(h=h, half=half, e=o["E"] / o["M"], tilt=t, out=[a - t, c - t], ratio=((c - t) / (a - t)) ** .5))
    return out


JOBS = dict(rings_a1=rings("a", (14, 20)), rings_a2=rings("a", (28, 40)), rings_b=rings("b", (20, 28, 40)), rings_c=rings("c", (20, 40)), tubes=tubes,
            current_20=current(20, (0., .03, .1, 1.)), current_40=current(40, (0., .01, .1, 1.)), neutral=neutral, crosscheck=crosscheck, resolution=resolution)

if __name__ == "__main__":
    if sys.argv[1:] == ["list"]:
        print(*JOBS)
        sys.exit()
    OUT.mkdir(parents=True, exist_ok=True)
    for j in sys.argv[1:]:
        t = time.time()
        d = JOBS[j]()
        (OUT / f"{j}.json").write_text(json.dumps(d, indent=1, default=float) + "\n")
        print(f"{j} {time.time() - t:.0f}s", flush=True)
