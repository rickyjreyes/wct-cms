"""Third derivation of F_p, G_p and k_p, sharing no formula or code with loop_field.py: Fourier modes on the ring instead of integration by parts.

A ring carries 1/r^k with r^2 = 2 - 2 cos(u) + a^2 between points an angle u apart. Its Fourier coefficients are Legendre functions, known in closed form for any
core a:  int cos(m u) r^(-2 l) du = 2 pi q^(m + l) (l)_m/m! 2F1(l, l + m; m + 1; q^2),  q + 1/q = 2 + a^2.
The second-order change of every double integral is a trigonometric polynomial in u times such powers, so the answer is a finite sum: no quadrature, no
extrapolation, core 10^-9 taken literally. Displacements are arbitrary to second order (jets below), length is restored by rescaling the ring.
"""
import json
import sys

import mpmath as mp

mp.mp.dps = 60
A = mp.mpf(10) ** -9


def kernel(l, m, a):
    q = 1 + a * a / 2 - a * mp.sqrt(1 + a * a / 4)
    return 2 * mp.pi * q ** (m + l) * mp.rf(l, m) / mp.factorial(m) * mp.hyp2f1(l, l + m, m + 1, q * q, zeroprec=2000)


class Ring:
    """Holds the coefficients for one core radius."""

    def __init__(self, a, top):
        self.a = a
        self.k = {l: [kernel(mp.mpf(l) / 2, m, a) for m in range(top + 1)] for l in (-1, 1, 3, 5)}

    def total(self, f, deg):
        """oint oint of sum_l f(t, u)[l] r^(-l), with f trigonometric of degree <= deg in both angles."""
        N = 2 * deg + 2
        ang = [2 * mp.pi * j / N for j in range(N)]
        mean = [{} for _ in ang]
        for i, u in enumerate(ang):
            for t in ang:
                for l, v in f(t, u).items():
                    mean[i][l] = mean[i].get(l, 0) + v / N
        out = mp.mpf(0)
        for l in {k for m in mean for k in m}:
            for m in range(deg + 1):
                c = sum(mean[i].get(l, 0) * mp.cos(m * ang[i]) for i in range(N)) / N * (1 if m == 0 else 2)
                out += c * self.k[l][m]
        return 2 * mp.pi * out


dot = lambda x, y: sum(i * j for i, j in zip(x, y))
add = lambda x, y, s=1: [i + s * j for i, j in zip(x, y)]
mul = lambda c, x: [c * i for i in x]


def frame(t):
    return [mp.cos(t), mp.sin(t), mp.mpf(0)], [-mp.sin(t), mp.cos(t), mp.mpf(0)], [mp.mpf(0), mp.mpf(0), mp.mpf(1)]


def shift(p, plane, t):
    """Displacement and its derivative along the ring; in the plane the tangential part keeps the length to first order."""
    er, et, ez = frame(t)
    c, s = mp.cos(p * t), mp.sin(p * t)
    if not plane:                                                     # p = 0: the whole ring moves along its axis
        return mul(c, ez), mul(-p * s, ez)
    return add(mul(c, er), mul(-s / p, et)), add(mul(-p * s + s / p, er), mul(c - c, et))


def static(R, R2, p, plane):
    """-(second-order change of oint oint t.t'/r at fixed length)/pi."""
    def second(t, u):
        x, X, y, Y = frame(t)[0], frame(t)[1], frame(t + u)[0], frame(t + u)[1]
        (a, da), (b, db) = shift(p, plane, t), shift(p, plane, t + u)
        d, D = add(x, y, -1), add(a, b, -1)
        tt, t1, t2 = dot(X, Y), dot(da, Y) + dot(X, db), dot(da, db)
        return {1: t2, 3: -t1 * dot(d, D) - tt * dot(D, D) / 2, 5: mp.mpf(3) / 2 * tt * dot(d, D) ** 2}
    n0 = R.total(lambda t, u: {1: mp.cos(u)}, 4)
    # length to second order: oint (|t + e d'| - 1) = e^2/2 oint (transverse part of d')^2
    grow = mp.mpf(p * p) / 4 if not plane else (p - mp.mpf(1) / p) ** 2 / 4
    slope = n0 - (R2.total(lambda t, u: {1: mp.cos(u)}, 4) - n0) / mp.log(R2.a / R.a)
    return -(R.total(second, 2 * p + 4) - grow * slope) / mp.pi


def inertia(R, R2, p, plane):
    """k_p. A piece of line at velocity v that is neutral at rest is the four-current  (v_l, t (1 - v^2/2) + v_l v), v_l = v.t.  Lagrangian: half the double integral of
    (J.J' - rho rho') with the time-symmetric Green function 1/r + (r/2) d_t d_t' to second order in v, per I^2 v0^2/(4 pi)."""
    def lag(t, u):
        x, X, y, Y = frame(t)[0], frame(t)[1], frame(t + u)[0], frame(t + u)[1]
        (v, dv), (w, dw) = shift(p, plane, t), shift(p, plane, t + u)
        d = add(x, y, -1)
        vl, wl, tt = dot(v, X), dot(w, Y), dot(X, Y)
        J2 = -(dot(v, v) + dot(w, w)) / 2 * tt + vl * dot(v, Y) + wl * dot(w, X)
        o = {1: (J2 - vl * wl) / 2, -1: mp.mpf(0), 3: mp.mpf(0)}
        # -(1/4) d_t d_t' [ t.t' r ]:  t.t' has rates dv.Y and X.dw, r has rates d.v/r and -d.w/r
        o[-1] -= dot(dv, dw) / 4
        o[1] -= (-dot(dv, Y) * dot(d, w) + dot(X, dw) * dot(d, v)) / 4
        o[1] -= -tt * dot(v, w) / 4
        o[3] -= tt * dot(d, v) * dot(d, w) / 4
        if plane:                                                     # charge conservation: rho = v_l needs the current I1 with I1' = -rho_t; v_l = -sin(ps)/p, so I1 = -(cos(ps)/p^2) d^2 eps/dt^2
            D = add(v, w, -1)                                         # coupled to the first-order change of t.t'/r; by parts in time: + eps_t^2 cos(ps)/p^2
            f = (mp.cos(p * t) + mp.cos(p * (t + u))) / (2 * p * p)
            o[1] += f * (dot(dv, Y) + dot(X, dw))
            o[3] += -f * tt * dot(d, D)
        return o
    n0 = R.total(lambda t, u: {1: mp.cos(u)}, 4)
    W = n0 / (8 * mp.pi)
    slope = W - (R2.total(lambda t, u: {1: mp.cos(u)}, 4) / (8 * mp.pi) - W) / mp.log(R2.a / R.a)
    L = R.total(lag, 2 * p + 4) / (4 * mp.pi) / (1 if p else 2)          # mean square of the displacement: 1/2 for a wave, 1 for p = 0
    return 2 * (W + (4 * L - (slope / p ** 2 if plane else 0)) / (1 + mp.mpf(1) / p ** 2 if plane else 1))


def closed(p):
    S = sum(mp.mpf(1) / (2 * j - 1) for j in range(1, p + 1))
    q = mp.mpf(p) ** 2
    return dict(F=(2 * q - 1.5) * S - q / 2, G=(2 * q - .5) * S - q / 2 - 1, k_out=12 * q / (4 * q - 1) - 2 * S, k_in=(3 * q - 1 - 2 * q * S) / (q + 1))


def main(out, top):
    R, R2 = Ring(A, 2 * top + 5), Ring(A * (1 + mp.mpf(10) ** -15), 6)
    rows, worst = [], mp.mpf(0)
    for p in range(1, top + 1):
        c = closed(p)
        v = dict(F=static(R, R2, p, False), G=static(R, R2, p, True), k_out=inertia(R, R2, p, False), k_in=inertia(R, R2, p, True))
        rows.append(dict(p=p, **{k: mp.nstr(v[k], 18) for k in v}, off={k: float(abs(v[k] - c[k])) for k in v}))
        worst = max(worst, *(abs(v[k] - c[k]) for k in v))
    move = dict(axis=mp.nstr(inertia(R, R2, 0, False), 6), sideways_static=rows[0]["G"][:8] + "e" + rows[0]["G"].split("e")[-1], sideways_inertia=rows[0]["off"]["k_in"], tilt_static=rows[0]["off"]["F"])
    r = dict(core=float(A), largest_difference=float(worst), rigid_motion=move, rows=rows)
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 10)
    print(r["largest_difference"])
    for v in r["rows"]:
        print(v)
