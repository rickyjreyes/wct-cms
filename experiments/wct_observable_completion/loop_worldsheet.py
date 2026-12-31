"""Thin relativistic loops carrying a phase wave: exact spectrum of the leading worldsheet action.

S = int d^2 sigma sqrt(-h) P(X),  X = -h^{ab} d_a theta d_b theta = w^2 - q^2 on the background, theta = n phi - w t, q = n/R, c = 1.
P is any function: it is what is left of the field theory after the cross-section has been solved. K = P', K1 = P''.
symbolic()  derives the equilibrium, the energy, the spin, and the pencils for both kinds of bending from the metric.
in_plane()  roots of the in-plane pencil for given numbers.
"""
import numpy as np
import sympy as sy


def symbolic():
    t, f, e = sy.symbols("t phi epsilon", real=True)
    R, w, n, P, K, K1 = sy.symbols("R w n P K K1", positive=True)
    x, y, z = (sy.Function(s)(t, f) for s in ("x", "y", "z"))
    r, th = R + e * x, n * f - w * t + e * y
    X = [r * sy.cos(f), r * sy.sin(f), e * z]
    d = lambda g, v: sy.diff(g, v)
    htt = -1 + sum(d(c, t) ** 2 for c in X)
    htf = sum(d(c, t) * d(c, f) for c in X)
    hff = sum(d(c, f) ** 2 for c in X)
    htt, htf, hff = (sy.expand(sy.simplify(g)) for g in (htt, htf, hff))
    D = htf ** 2 - htt * hff
    chi = -(hff * d(th, t) ** 2 - 2 * htf * d(th, t) * d(th, f) + htt * d(th, f) ** 2) / (-D)
    chi = sy.series(sy.together(chi), e, 0, 3).removeO()
    c0 = sy.simplify(chi.coeff(e, 0))
    dc = sy.expand(chi - chi.coeff(e, 0))
    L = sy.series(sy.sqrt(D), e, 0, 3).removeO() * (P + K * dc + K1 * dc ** 2 / 2)
    L = sy.expand(L)
    first, second = sy.simplify(L.coeff(e, 1)), sy.expand(L.coeff(e, 2))
    q = n / R
    # first order in x: T^{phi phi} = 0
    balance = sy.simplify(first.coeff(x))
    Txx = sy.simplify(P + 2 * K * q ** 2)
    out = dict(chi=sy.simplify(c0 - (w ** 2 - q ** 2)), balance=sy.simplify(balance - Txx), Pval=-2 * K * q ** 2)
    # pencils for exp(i(p phi - s t))
    p, s = sy.symbols("p s")
    fields = (x, y, z)
    pen = sy.zeros(3, 3)
    amps = sy.symbols("a0:3")
    bars = sy.symbols("b0:3")
    wave = {g: a * sy.exp(sy.I * (p * f - s * t)) + b * sy.exp(-sy.I * (p * f - s * t)) for g, a, b in zip(fields, amps, bars)}
    S2 = second.subs(wave).doit()
    S2 = sy.expand(S2)
    S2 = sum((m for m in sy.Add.make_args(sy.expand(sy.powsimp(S2))) if not m.has(sy.exp)), sy.Integer(0))
    for i in range(3):
        for j in range(3):
            pen[i, j] = sy.simplify(sy.diff(S2, bars[i], amps[j]).subs(P, out["Pval"]))
    out.update(pencil=pen, symbols=dict(p=p, s=s, R=R, w=w, n=n, K=K, K1=K1))
    return out


def in_plane_poly(out):
    """Determinant of the (radius, phase) block divided by its trivial factors, as a polynomial in s."""
    S = out["symbols"]
    det = sy.factor(sy.together(out["pencil"][:2, :2].det()))
    return sy.Poly(sy.numer(det), S["s"]), sy.denom(det)


def out_of_plane(out):
    S = out["symbols"]
    return sy.factor(out["pencil"][2, 2]), sy.solve(out["pencil"][2, 2], S["s"])


def in_plane(p, w, q, R, k1, poly=None):
    """Frequencies of the in-plane modes. k1 = P''/P'."""
    global _POLY
    if poly is None:
        try:
            poly = _POLY
        except NameError:
            o = symbolic()
            P, _ = in_plane_poly(o)
            S = o["symbols"]
            _POLY = poly = [sy.lambdify([S[k] for k in ("p", "w", "n", "R", "K", "K1")], c) for c in P.all_coeffs()]
    return np.roots([complex(c(p, w, q * R, R, 1.0, k1)) for c in poly])


if __name__ == "__main__":
    o = symbolic()
    print("chi", o["chi"], "balance", o["balance"])
    print("out of plane", out_of_plane(o))
    P, D = in_plane_poly(o)
    print("in plane", sy.factor(P.as_expr()), "/", D)
