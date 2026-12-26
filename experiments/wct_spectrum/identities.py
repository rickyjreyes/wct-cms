"""Computer-algebra and high-precision checks of the formulas in the derivation.   python identities.py   (about 15 s)"""
import numpy as np
import sympy as sp

import collective_operator as co
import loop_geometry as lg


def operator():
    H, y = co.derive()
    p, R, B, q, Bm, Bq = (y[k] for k in ("p", "R", "B", "q", "Bm", "Bq"))
    v = {R: sp.Rational(31, 2), B: 381, q: sp.Rational(9, 16), y["gqq"]: 559, y["gmq"]: sp.Rational(-61, 100), y["gmm"]: sp.Rational(1, 900), Bm: sp.Rational(3, 5), Bq: 9000}
    c = dict(B=381., q=9 / 16, gqq=559., gmq=-.61, gmm=1 / 900, Bm=.6, Bq=9000.)
    ok = True
    for n in (0, 2, 3):
        h, out = co.stiffness(c, 15.5, n)
        N = np.array(H.subs(v).subs(p, n).evalf(), complex)
        ok &= np.allclose(N[:3, :3], h, rtol=1e-10) and np.isclose(N[3, 3], out)
    shift = sp.Matrix([1, -sp.I * q, 0, 0])                            # shift by a: xi = a cos phi and chi = q a sin phi
    tilt = H[3, 3].subs(p, 1)
    P = sp.Symbol("P", positive=True)
    # inextensible, isotropic inertia (mu q^2 = S): eliminate the density and the stretch
    r = lambda p: (p * p - 1) ** 2 * p * p / sp.Integer(p * p + 1)
    return dict(matrix=bool(ok), in_plane_shift=sp.simplify(H.subs(p, 1) * shift) == sp.zeros(4, 1), tilt=sp.simplify(tilt) == 0, isotropic_in_plane=sp.sqrt(r(3) / r(2)) == 2 * sp.sqrt(2),
                phase=sp.simplify(H.subs(p, 0) * sp.Matrix([0, 1, 0, 0])) == sp.zeros(4, 1), sqrt6=sp.sqrt(sp.Rational(9 * 8, 4 * 3)) == sp.sqrt(6))


def slope_operator():
    """Out-of-plane second variation of a planar elastica: tangent components are zero modes of M."""
    s, L = sp.symbols("s Lambda")
    t, k = sp.Function("theta")(s), None
    k = sp.diff(t, s)
    kpp = -k ** 3 / 2 + L * k                                          # elastica
    first = sp.Symbol("c")                                             # its first integral in frame form: kappa' and kappa^2/2 - Lambda are the force components
    y = sp.cos(t)
    M = -sp.diff(y, s, 2) - sp.Rational(3, 2) * k ** 2 * y + L * y
    # force F = (kappa^2/2 - Lambda) T + kappa' N is constant; along x:  (k^2/2 - L) cos t - k' sin t = Fx
    kp = sp.diff(k, s)
    Fx = (k ** 2 / 2 - L) * sp.cos(t) - kp * sp.sin(t)
    dF = sp.diff(Fx, s).subs(sp.diff(t, s, 3), kpp)
    return dict(force_constant=sp.simplify(dF) == 0, M_of_tangent=sp.simplify(M + Fx) == 0 or sp.simplify(sp.expand(M + (k ** 2 / 2 - L) * sp.cos(t) - kp * sp.sin(t))) == 0)


def self_field():
    f = lambda p: float((2 * p * p - sp.Rational(3, 2)) * sp.Rational(str(lg.odd_sum(p))) - sp.Rational(p * p, 2))
    return dict(closed_sum=all(abs(f(p) - lg.field_number(p)) < 1e-4 for p in range(1, 9)), tilt=f(1) == 0)


def tower():
    import mpmath as mp
    a, k = mp.mpf("0.2"), mp.sqrt(mp.mpf("0.2"))
    ok = True
    for l in (1, 4):
        I = mp.quad(lambda r: mp.exp(-a * r) * mp.besselj(l + .5, k * r) ** 2, mp.linspace(0, 200, 60))
        z = 1 + a * a / 2 / k ** 2
        Q = mp.quad(lambda x: mp.legendre(l, x) / (z - x), [-1, 0, 1]) / 2
        ok &= abs(I - Q / mp.pi / k) < 1e-8
    A, m = sp.symbols("A m", positive=True)
    kc2 = 1 / (1 + A)
    t = sp.sqrt((1 + A) * m ** 2 - 1)
    im2 = kc2 * (sp.sqrt(1 + t ** 2) - 1) / 2                          # (Im kb)^2 from kb^2 = kc^2 (1 + i t)
    return dict(neumann=bool(ok), angle=sp.simplify(1 + 4 * im2 / (2 * kc2) - m * sp.sqrt(1 + A)) == 0)


if __name__ == "__main__":
    for f in (operator, slope_operator, self_field, tower):
        print(f.__name__, f())
