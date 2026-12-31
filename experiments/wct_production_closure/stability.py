"""Three-dimensional evolution runs of Protocol G (G6, G7): python stability.py out.json case [options as key=value].

cases  ring     the ring relaxed on the three-dimensional mesh, to compare its energy with lumps
       mode     length-keeping displacement with p waves, amplitude amp * R, in or out of the plane; frequency by a fit to the measured Fourier component
       kick     random smooth velocities with a given share of the rest energy
       lump     friction descent from a compact configuration of given degree (rational-map start), or from rings side by side
All runs: gauge field A included, photon left out (its share of the energy is below 1%); no symmetry imposed; the outer layer is held.
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import least_squares

from ring3d import Box, ring, wave


def frequency(t, y, guess):
    """Angular frequency of y(t) = a cos wt + b sin wt + c, plus slow damping."""
    t, y = np.array(t), np.array(y)

    def f(v):
        e = np.exp(-v[1] * t)
        A = np.stack([e * np.cos(v[0] * t), e * np.sin(v[0] * t), np.ones_like(t)], 1)
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        return A @ c - y
    best = min((least_squares(f, [w, 0.]) for w in guess * np.linspace(.6, 1.5, 19)), key=lambda r: r.cost)
    return float(best.x[0]), float(np.sqrt(2 * best.cost / len(t)) / (np.std(y) + 1e-300))


def rational(b, n, B, size=1.6):
    """Hedgehog-like start of degree B: rational map z^B (torus) for B = 1, 2, or the known minimal maps for B = 3 to 6 (tetrahedral, cubic, D2d, D4d)."""
    x, y, z = b.x
    r = np.sqrt(x * x + y * y + z * z) + 1e-9
    w = (x + 1j * y) / (r + z + 1e-12)
    if B == 3:
        q = 1j * np.sqrt(3)
        R = (q * w ** 2 - 1) / (w * (w ** 2 - q) + 1e-300)
    elif B == 4:
        q = 2j * np.sqrt(3)
        R = (w ** 4 + q * w ** 2 + 1) / (w ** 4 - q * w ** 2 + 1 + 1e-300)
    elif B == 5:                                                      # D2d and D4d maps of Houghton, Manton and Sutcliffe
        R = w * (3.07 + 3.94j * w ** 2 + w ** 4) / (1 + 3.94j * w ** 2 + 3.07 * w ** 4 + 1e-300)
    elif B == 6:
        R = (w ** 4 + .16j) / (w ** 2 * (.16j * w ** 4 + 1) + 1e-300)
    else:
        R = w ** B
    m = np.abs(R) ** 2
    N = np.stack([2 * R.real / (1 + m), 2 * R.imag / (1 + m), (1 - m) / (1 + m)])
    N = np.nan_to_num(N, nan=0.)
    f = np.pi * np.exp(-(r / size / max(B, 1) ** .5) ** 1.5)
    b.f[..., 0], b.f[..., 1] = np.cos(f), np.sin(f) * N[2]
    b.f[..., 2], b.f[..., 3] = np.sin(f) * N[0], np.sin(f) * N[1]
    b.f[..., :4] /= np.sqrt((b.f[..., :4] ** 2).sum(-1, keepdims=True))
    b.f[..., 4:] = 0
    b.p[...] = 0
    # degree sign as for the rings
    if b.energies()[2] > 0:
        b.f[..., 3] *= -1
    b.f = np.ascontiguousarray(b.f)


def main(out, case, **o):
    t0 = time.time()
    v = lambda k, d: type(d)(o.get(k, d))
    n, h, s, m2 = v("n", 6), v("h", .25), v("s", 1.), v("m2", .1)
    log = []
    if case == "lump":
        b = Box(v("half", 7.), v("height", 7.), h, s, m2)
        rational(b, None, n, v("size", 1.6))
        E = []
        for i in range(v("rounds", 60)):
            b.run(v("dt", .05), 40, friction=v("friction", .6))
            e = b.energies()
            E.append([float(q) for q in e])
            if i > 8 and abs(E[-1][1] + E[-1][0] - E[-6][1] - E[-6][0]) < 2e-5 * E[-1][1]:
                break
        for i in range(v("gentle", 0)):                               # weak friction: strong friction holds soft motions back (rate omega^2 / friction)
            b.run(v("dt", .05), 40, friction=.1)
            E.append([float(q) for q in b.energies()])
            if i > 15 and abs(E[-1][1] + E[-1][0] - E[-11][1] - E[-11][0]) < 1e-5 * E[-1][1]:
                break
        rest = [E[-1][1]]                                             # then momenta removed at every maximum of the kinetic energy, until the energy stands still
        while v("settle", 0) and len(rest) < 1 + v("settle", 0):
            b.relax(12., v("dt", .05))
            rest.append(float(b.energies()[1]))
            if rest[-2] - rest[-1] < 1e-5 * rest[-1]:
                break
        E.append([float(q) for q in b.energies()])
        if "save" in o:
            np.save(o["save"], b.f.astype(np.float32))
        w = b.f[..., 2] ** 2 + b.f[..., 3] ** 2
        c = [float((w * a).sum() / w.sum()) for a in b.x]
        I = np.array([[float((w * (p - q) * (r - u)).sum() / w.sum()) for r, u in zip(b.x, c)] for p, q in zip(b.x, c)])
        r = dict(case=case, n=n, h=h, s=s, m2=m2, energies=E, E=E[-1][1], kinetic=E[-1][0], degree=E[-1][2], per_turn=E[-1][1] / n, moments=np.linalg.eigvalsh(I).tolist(), turns=b.turns(), settled=rest)
    elif case == "ring":                                              # the ring on the same mesh as the lumps, for a fair comparison
        g = ring(n, .16, s, m2)
        b = Box(v("half", round((g.R + 4.2) / h) * h), v("height", 4.2), h, s, m2)
        b.fill(g)
        E = b.relax(v("relax", 24.), v("dt", .05))
        e = b.energies()
        r = dict(case=case, n=n, h=h, s=s, m2=m2, E=float(e[1]), axial=g.E, axial_h=.16, degree=float(e[2]), per_turn=float(e[1] / n), R=g.R, relaxed=[E[0], E[-1]], turns=b.turns())
    else:
        g = ring(n, .2, s, m2)
        R = g.R
        b = Box(v("half", round((R + 4.4) / h) * h), v("height", round(4.25 / h) * h), h, s, m2)
        b.fill(g)
        E = b.relax(v("relax", 40.))
        rest = b.energies()[1]
        if case == "mode":
            p, amp, plane = v("p", 2), v("amp", .05), bool(v("plane", 1))
            b0 = b.f.copy()
            b.fill(g)
            base = b.f.copy()
            b.fill(g, shift=wave(R, p, amp * R, plane))
            b.f = base_add(b0, base, b.f)
        else:
            b.kick(v("share", .01) * rest, v("seed", 1))
        dt, T, every = v("dt", .1), v("time", 300.), v("every", 2.)
        k = int(round(every / dt))
        log = [b.measure()]
        for _ in range(int(round(T / every))):
            b.run(dt, k, sponge=bool(v("sponge", 0)))
            log.append(b.measure())
            if not np.isfinite(log[-1]["V"]) or abs(log[-1]["degree"] - log[0]["degree"]) > .5 * abs(log[0]["degree"]):
                break
        tot = [m["K"] + m["V"] for m in log]
        r = dict(case=case, n=n, h=h, s=s, m2=m2, options=o, R=R, rest=rest, relaxed=[E[0], E[-1]], energy_change=(tot[-1] - tot[0]) / tot[0], energy_change_max=float(np.abs(np.array(tot) - tot[0]).max() / tot[0]),
                 degree=[min(m["degree"] for m in log), max(m["degree"] for m in log)], gap=max(m["gap"] for m in log), log=log)
        if case == "mode":
            y = [m["inp" if plane else "out"][p][0] for m in log]
            r["omega"], r["misfit"] = frequency([m["t"] for m in log], y, float(o["guess"]))
    r["seconds"] = time.time() - t0
    json.dump(r, open(out, "w"))
    return r


def base_add(relaxed, base, moved):
    """Moved field with the lattice relaxation of the resting ring added on top (rotation of n on the sphere to first order)."""
    f = moved + (relaxed - base)
    f[..., :4] /= np.sqrt((f[..., :4] ** 2).sum(-1, keepdims=True))
    return np.ascontiguousarray(f)


if __name__ == "__main__":
    r = main(sys.argv[1], sys.argv[2], **dict(a.split("=") for a in sys.argv[3:]))
    print({k: q for k, q in r.items() if k not in ("log", "energies")})
