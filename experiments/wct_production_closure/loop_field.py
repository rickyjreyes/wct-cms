"""Self-field of a thin neutral current ring to first order in alpha: static stiffness and inertia, for every number of waves p, proved.

Units R = 1, current I, Heaviside. W = (I^2/2) oint oint t.t'/(4 pi r) is taken off the energy at fixed winding. x = I^2 R^2/(4 pi B), y = I^2 R/(2 M) = alpha M R/(2 pi n^2).
  static   w^2 (B/U R^4)^-1 = p^2 (p^2 - 1) + x F_p  (out),   p^2 [ (p^2 - 1)^2 + x G_p ]/(p^2 + 1)  (in)
           F_p = (2 p^2 - 3/2) S_p - p^2/2,  G_p = (2 p^2 - 1/2) S_p - p^2/2 - 1,  S_p = 1 + 1/3 + ... + 1/(2p - 1)
  inertia  1 + y k_p, relative to M/(2 pi R) per length with M the whole rest mass, field included.
Method: the curve is given by its unit tangent, so its length is fixed to second order and the core size drops out. The mean over the base point is done by hand
(formulas below), which leaves int_0^pi g(u) du, 2u the angle between the two points. g is a polynomial in X = cos u, U = cos 2pu, V = sin 2pu over powers of
Y = sin u. prove() finds, with p a symbol, constants such that  g = d/du [primitive] + c0 (1 - U)/(2Y) + c1 Y + c2 Y U.
The three elementary integrals are 2 S_p, 2 and -2/(4p^2 - 1). direct() checks all of it by brute force on displaced curves with a finite core.
"""
import json
import sys

import numpy as np
import sympy as sy

p = sy.Symbol("p", positive=True)
X, Y, U, V, SS = sy.symbols("X Y U V S_p")
S_P = lambda k: sum(1 / (2 * j - 1) for j in range(1, k + 1))
r0, c2, s2 = 2 * Y, 1 - 2 * Y ** 2, 2 * X * Y                          # chord, cos 2u, sin 2u


def tidy(e):
    """X^2 = 1 - Y^2, V^2 = 1 - U^2: normal form, linear in X and V."""
    e = sy.expand(e)
    P = sy.Poly(e, X, V)
    return sy.expand(sum(k * X ** (i % 2) * (1 - Y ** 2) ** (i // 2) * V ** (j % 2) * (1 - U ** 2) ** (j // 2) for (i, j), k in P.terms()))


def halves(e, C, S):
    """cos^2 pu, sin^2 pu, sin pu cos pu in terms of U, V."""
    P = sy.Poly(sy.expand(e), C, S)
    val = {(0, 0): 1, (2, 0): (1 + U) / 2, (0, 2): (1 - U) / 2, (1, 1): V / 2}
    return sum(k * val[m] for m, k in P.terms())


def integrands():
    """Mean over the base point, per eps^2 (static) or per eps_t^2 (inertia, in units I^2/(4 pi) x 2 pi x 2)."""
    C, S = sy.symbols("C S")                                          # cos pu, sin pu
    Js = (S * X - C * Y) / (p - 1) - (S * X + C * Y) / (p + 1)         # int_-u^u sin pt sin t dt
    Jc = (S * X - C * Y) / (p - 1) + (S * X + C * Y) / (p + 1)
    # out: z = eps cos ps, tangent slope psi = -p eps sin ps, horizontal direction turning uniformly
    out = p ** 2 * (U - c2) / (2 * r0) + c2 * (p ** 2 / (4 * r0) - (1 - U) / (2 * r0 ** 3))
    # in: tangent angle s + a sin ps with a = eps (p^2 - 1)/p
    a2 = ((p ** 2 - 1) / p) ** 2
    inn = a2 * halves(c2 * (sy.Rational(1, 4) / r0 - Jc ** 2 / (4 * r0 ** 3) + Js ** 2 / (2 * r0 ** 3)) - s2 * S * Js / r0 ** 2 - c2 * S ** 2 / r0, C, S)
    return dict(F=tidy(out), G=tidy(inn))


def inertia_integrands():
    """Velocity-dependent field Lagrangian for eps(t): integrand g with L = (I^2/4 pi) eps_t^2 x 2 pi x 2 int_0^pi g du, mean over the base point included.
    N0 = t.t'/r is the integrand of 2 W 4 pi/I^2."""
    C, S = sy.symbols("C S")
    c, s = sy.symbols("c s")                                          # cos, sin of p x base angle

    def mean(e):
        P = sy.Poly(sy.expand(e), c, s)
        val = {(0, 0): 1, (2, 0): sy.Rational(1, 2), (0, 2): sy.Rational(1, 2), (1, 1): 0}
        return halves(sum(k * val[m] for m, k in P.terms()), C, S)
    N0 = c2 / r0
    # out of the plane: v = cos(p angle) along z, tangent velocity -p sin
    ca, cb = c * C - s * S, c * C + s * S
    sa, sb = s * C + c * S, s * C - c * S
    ret = -sy.Rational(1, 4) * mean(p ** 2 * sa * sb * r0 - c2 * ca * cb / r0)
    slow = -sy.Rational(1, 2) * mean(ca ** 2) * N0                     # -(v^2 + v'^2)/4 each, both ends equal in the mean
    out = ret + slow
    # in the plane: frames at +u and -u seen from the base direction
    ra, ta = sy.Matrix([X, Y]), sy.Matrix([-Y, X])
    rb, tb = sy.Matrix([X, -Y]), sy.Matrix([Y, X])
    va, vb = ca * ra - sa / p * ta, cb * rb - sb / p * tb              # velocities per eps_t
    qa, qb = (-p + 1 / p) * sa * ra, (-p + 1 / p) * sb * rb  # tangent velocities: (xi' - eta) along the radius
    d = sy.Matrix([0, 1])                                             # direction from the second to the first point
    tt = c2
    dot = lambda i, j: (i.T * j)[0]
    ret = -sy.Rational(1, 4) * mean(dot(qa, qb) * r0 + dot(qa, tb) * -dot(d, vb) + dot(ta, qb) * dot(d, va) - tt * (dot(va, vb) - dot(d, va) * dot(d, vb)) / r0)
    slow = -sy.Rational(1, 2) * mean(ca ** 2 + sa ** 2 / p ** 2) * N0
    along = sy.Rational(1, 2) * mean(-sa / p * dot(va, tb) - sb / p * dot(vb, ta)) / r0
    charge = -sy.Rational(1, 2) * mean(sa * sb / p ** 2) / r0
    # current I1 = -(I eps_tt/p^2) cos: couples to the first-order change of t.t'/r; by parts eps eps_tt -> -eps_t^2
    xa, xb = ca * ra - sa / p * ta, cb * rb - sb / p * tb
    first = (dot(qa, tb) + dot(ta, qb)) / r0 - tt * dot(d, xa - xb) / r0 ** 2
    supply = mean((ca + cb) / 2 * first) / p ** 2
    inn = ret + slow + along + charge + supply
    return {"out": tidy(out), "in": tidy(inn), "N0": tidy(N0)}


def prove(g, name=""):
    """Closed form of int_0^pi g du. Returns value, or (value without the log, coefficient of the log) when g ~ c/u at the ends."""
    A = sy.symbols("a0:8")
    c0, c1, c3, lg = sy.symbols("c0 c1 c3 lg")
    prim = (A[0] + A[1] * U) * X / Y ** 2 + A[2] * V / Y + A[3] * V * Y + (A[4] + A[5] * U) * X + A[6] * V * Y ** 3 + A[7] * U * X * Y ** 2
    D = lambda e: sy.diff(e, X) * (-Y) + sy.diff(e, Y) * X + sy.diff(e, U) * (-2 * p * V) + sy.diff(e, V) * 2 * p * U
    rest = c0 * (1 - U) / (2 * Y) + c1 * Y + c3 * Y * U + lg / Y
    e = tidy(sy.expand((g - D(prim) - rest) * Y ** 5))
    eq = sy.Poly(e, X, Y, U, V).coeffs()
    un = [*A, c0, c1, c3, lg]
    sol = sy.solve(eq, un, dict=True)
    assert len(sol) == 1, (name, sol)
    sol = {k: sy.factor(v) for k, v in sol[0].items()}
    free = {k: 0 for k in un if k not in sol}
    get = lambda k: sy.factor(sy.sympify(sol.get(k, 0)).subs(free))
    assert all(sy.simplify(v) == 0 for v in sy.Poly(sy.expand(e.subs({k: get(k) for k in un})), X, Y, U, V).coeffs()), name
    # ends: expand X/Y^2, V/Y at u = w and pi - w (X and V change sign, Y does not); the primitive is odd about the middle
    w = sy.Symbol("w", positive=True)
    at = sy.series(prim.subs({k: get(k) for k in un}).subs({X: sy.cos(w), Y: sy.sin(w), U: sy.cos(2 * p * w), V: sy.sin(2 * p * w)}), w, 0, 1).removeO()
    at = sy.expand(at)
    pole = sy.simplify(at.coeff(w, -2)), sy.simplify(at.coeff(w, -1))
    assert pole == (0, 0), (name, pole)
    val = -2 * at.coeff(w, 0) + get(c0) * 2 * SS + 2 * get(c1) - get(c3) * 2 / (4 * p ** 2 - 1)
    return sy.collect(sy.expand(sy.simplify(val)), SS, sy.factor), sy.factor(get(lg))


def closed():
    g = integrands()
    r = {}
    for k in ("F", "G"):
        v, lg = prove(g[k], k)
        assert lg == 0
        r[k] = sy.collect(sy.expand(-4 * v), SS, sy.factor)
    i = inertia_integrands()
    n0, l0 = prove(i["N0"], "N0")
    # Units I^2 R. W = (n0 + l0 Lam)/2, Lam = 2 ln(2 R/core); tension of the field 2 pi R T = dW/dlnR at fixed current = W + l0.
    # Kinetic energy (1/2) eps_t^2 [ pi U (1 + 1/p^2) + 2 L - T pi/p^2 ], 2 pi U = M + W. A line sliding along itself at v has, from the core, the extra
    # I^2 v^2/(8 pi) per length (int a^2/(s^2 + a^2)^(3/2) ds = 2 in the retardation term), which a sharp cut misses.
    for k, pl in (("out", 0), ("in", 1)):
        v, lg = prove(i[k], k)
        v += pl / (8 * p ** 2)
        W, Wl = n0 / 2, l0 / 2
        tot = lambda a, w, ten: (w + (4 * a - pl * ten / p ** 2) / (1 + pl / p ** 2))
        r["k_" + k] = sy.collect(sy.expand(sy.simplify(2 * tot(v, W, W + l0))), SS, sy.factor)
        assert sy.simplify(tot(lg, Wl, Wl)) == 0                      # no logarithm left
    return r


def values(e, k):
    s = sum(sy.Rational(1, 2 * j - 1) for j in range(1, k + 1))
    return sy.nsimplify(e.subs({SS: s, p: k}))


def direct(k, plane, a, N):
    """The same four numbers from double sums over a ring with core a: static by displaced curves of fixed length, inertia by moving ones. No averaging, no algebra."""
    t = 2 * np.pi * np.arange(N) / N
    f = np.fft.fftfreq(N, 1 / N)
    der = lambda v: np.fft.ifft(1j * f * np.fft.fft(v, axis=-1), axis=-1).real
    e_r, e_t, z = np.array([np.cos(t), np.sin(t), 0 * t]), np.array([-np.sin(t), np.cos(t), 0 * t]), np.array([0 * t, 0 * t, 0 * t + 1])
    c, s = np.cos(k * t), np.sin(k * t)

    def curve(eps):                                                   # unit speed, from the tangent
        if plane:
            ang = t + eps * (k * k - 1) / k * s
            T = np.array([-np.sin(ang), np.cos(ang), 0 * t])
        else:
            sl = -k * eps * s
            T = np.array([-np.sin(t) * np.sqrt(1 - sl ** 2), np.cos(t) * np.sqrt(1 - sl ** 2), sl])
        q = np.fft.fft(T, axis=1)
        q[:, 0] = 0
        with np.errstate(all="ignore"):
            x = np.fft.ifft(np.where(f == 0, 0, q / (1j * np.where(f == 0, 1, f))), axis=1).real
        return x, T

    def pairs(fun):
        out = 0.
        for m in range(N // 2 + 1):
            out += (1 if m in (0, N // 2) else 2) * fun(lambda v, m=m: np.roll(v, -m, -1)).sum()
        return out * (2 * np.pi / N) ** 2
    dot = lambda i, j: (i * j).sum(0)

    def N_geo(x, T):
        return pairs(lambda R: dot(T, R(T)) / np.sqrt(dot(x - R(x), x - R(x)) + a * a))
    h = 2e-3
    stat = -(N_geo(*curve(h)) + N_geo(*curve(-h)) - 2 * N_geo(*curve(0))) / 2 / h ** 2 / np.pi
    x, T = curve(0)
    x = e_r
    v = c * e_r - s / k * e_t if plane else c * z                      # velocity per eps_t
    vT = der(v)
    vl = dot(v, T)
    n0 = N_geo(x, T)

    def lag(R):
        d = x - R(x)
        r = np.sqrt(dot(d, d) + a * a)
        J2 = -.5 * (dot(v, v) + R(dot(v, v))) * dot(T, R(T)) + vl * dot(v, R(T)) + R(vl) * dot(R(v), T)
        ret = dot(vT, R(vT)) * r - dot(vT, R(T)) * dot(d, R(v)) / r + dot(T, R(vT)) * dot(d, v) / r - dot(T, R(T)) * (dot(v, R(v)) / r - dot(d, v) * dot(d, R(v)) / r ** 3)
        out = .5 * (J2 - vl * R(vl)) / r - .25 * ret
        if plane:                                                     # current that supplies the charge, against the first-order change of the coupling
            y = v
            dn = (dot(vT, R(T)) + dot(T, R(vT))) / r - dot(T, R(T)) * dot(d, y - R(y)) / r ** 3
            out = out + .5 * (c + R(c)) / k ** 2 * dn
        return out
    L = pairs(lag) / (4 * np.pi)                                      # per I^2 eps_t^2
    W = n0 / (8 * np.pi)
    b = a * 1.01                                                      # dW/dlnR at fixed core = W - dW/dln(core)
    n1 = pairs(lambda R: dot(T, R(T)) / np.sqrt(dot(x - R(x), x - R(x)) + b * b))
    ten = W - (n1 - n0) / (8 * np.pi) / np.log(1.01)
    s0 = 1 + 1 / k ** 2 if plane else 1
    return float(stat), float(2 * (W + (4 * L - (ten / k ** 2 if plane else 0)) / s0))


def levels(kmax=6):
    """omega^2 U R^4/B = u a + v b with u = 1, v = x: exact rational coefficients, and every level from 2- and 2+ alone."""
    r = closed()
    row = {}
    for k in range(2, kmax + 1):
        k2 = sy.Integer(k) ** 2
        row[f"{k}{'-' if k % 2 == 0 else '+'}"] = (k2 * (k2 - 1), values(r["F"], k), values(r["k_out"], k))
        row[f"{k}{'+' if k % 2 == 0 else '-'}"] = (k2 * (k2 - 1) ** 2 / (k2 + 1), k2 / (k2 + 1) * values(r["G"], k), values(r["k_in"], k))
    A = sy.Matrix([row["2-"][:2], row["2+"][:2]]).T
    rules = {n: [sy.nsimplify(c) for c in A.solve(sy.Matrix(v[:2]))] for n, v in row.items() if n[0] != "2"}
    return row, rules


def main(out):
    r = closed()
    row, rules = levels()
    d = {}
    for k in range(1, 6):
        for pl, (st, ki) in ((False, ("F", "k_out")), (True, ("G", "k_in"))):
            v = [direct(k, pl, a, N) for a, N in ((.08, 800), (.04, 1600), (.02, 3200))]
            for j, n in ((0, st), (1, ki)):
                d[f"{n}({k})"] = dict(proved=float(values(r[n], k)), direct=[w[j] for w in v])
    o = dict(closed={k: str(v) for k, v in r.items()}, direct=d, levels={k: [str(c) for c in v] for k, v in row.items()}, rules={k: [str(c) for c in v] for k, v in rules.items()})
    json.dump(o, open(out, "w"), indent=1)
    return o


if __name__ == "__main__":
    o = main(sys.argv[1])
    for k, v in o.items():
        print(k)
        for a, b in v.items():
            print("  ", a, b)
