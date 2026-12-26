"""Computer-algebra checks of the identities used in the derivation.  python symbolic.py"""
import sympy as sp

s, th, e, x, k, w, l, m, R = sp.symbols("s theta epsilon x k omega l m R", real=True)
B, S, P, tau, G, K, mu, q, L0 = sp.symbols("B S P tau G K mu q L0", positive=True)


def frame_locked():
    """(1/3)|d_s^2 (u Q)|^2 against the operator K_gamma, up to a total derivative."""
    kap, tor, u = (sp.Function(n)(s) for n in ("kappa", "tau", "u"))
    O = sp.Matrix([[0, -kap, 0], [kap, 0, -tor], [0, tor, 0]])
    d = lambda f: sp.diff(f, s)
    M = d(d(u)) * sp.eye(3) + 2 * d(u) * O + u * (O * O + d(O))               # Q^T d_s^2(uQ), because Q' = Q Omega
    left = (M.T * M).trace() / 3
    g = kap ** 2 + tor ** 2
    right = d(d(u)) ** 2 + 4 * g * d(u) ** 2 + u ** 2 * (sp.Rational(2, 3) * (g ** 2 + d(kap) ** 2 + d(tor) ** 2) - sp.Rational(4, 3) * d(d(g)))
    total = d(-sp.Rational(4, 3) * g * u * d(u) + sp.Rational(4, 3) * d(g) * u ** 2)
    first = d(u) * sp.eye(3) + u * O
    return dict(K_gamma=sp.simplify(sp.expand(left - right - total)) == 0, H_gamma=sp.simplify((first.T * first).trace() / 3 - d(u) ** 2 - 2 * g * u ** 2 / 3) == 0)


def circle_levels():
    """The same operators on a unit circle, from the plane-wave content of the frame components."""
    h = ((m + 1) ** 2 + (m - 1) ** 2 + m ** 2) / 3
    kk = ((m + 1) ** 4 + (m - 1) ** 4 + m ** 4) / 3
    return dict(H=sp.expand(h - m ** 2 - sp.Rational(2, 3)) == 0, K=sp.expand(kk - m ** 4 - 4 * m ** 2 - sp.Rational(2, 3)) == 0, K_is_not_H_squared=sp.expand(kk - h ** 2) != 0)


def bending(f=None):
    """Second variation of int f(kappa) ds about a balanced circle, f = kappa f', for l = 2 to 4 in both polarizations."""
    f0, f2 = sp.symbols("f0 f2", positive=True)                               # f0 = f'(1/R), f2 = f''
    out = {}
    for name in ("out", "in"):
        good = True
        for n in range(2, 5):                                                  # E2 is quadratic in l^2, so three values fix it
            c = sp.cos(n * th)
            X = sp.Matrix([(R - (e * c if name == "in" else 0)) * sp.cos(th), (R - (e * c if name == "in" else 0)) * sp.sin(th), e * c if name == "out" else 0])
            a, b = X.diff(th), X.diff(th, 2)
            v2, cr = a.dot(a), a.cross(b)
            t2 = lambda y: sp.series(y, e, 0, 3).removeO()
            v = t2(sp.sqrt(sp.expand(sp.trigsimp(v2)).subs(R, L0)))
            kp = t2((sp.sqrt(sp.expand(sp.trigsimp(cr.dot(cr))).subs(R, L0)) / sp.expand(sp.trigsimp(v2)).subs(R, L0) ** sp.Rational(3, 2)))
            dk = sp.expand(kp - 1 / L0)
            dens = sp.expand((f0 / L0 + f0 * dk + f2 * dk ** 2 / 2) * v).coeff(e, 2)
            E2 = sp.integrate(sp.expand(sp.expand_trig(dens)), (th, 0, 2 * sp.pi))
            want = sp.pi * f0 * n ** 2 * (n ** 2 - 1) / (2 * L0 ** 2) if name == "out" else sp.pi * f2 * (n ** 2 - 1) ** 2 / (2 * L0 ** 3)
            good &= sp.simplify(E2 - want) == 0
        out[name] = bool(good)
    return out


def modes():
    """Roots of the reduced equations of motion."""
    V = B * l ** 2 * (l ** 2 - 1) / R ** 4
    r = sp.solve(2 * S * tau * w ** 2 - 2 * P * w * l / R - V, w)
    ratio = sp.simplify((r[0] * r[1]).subs(l, 3) / (r[0] * r[1]).subs(l, 2))
    slow = -B * l * (l ** 2 - 1) / (2 * P * R ** 3)                              # leaves only the inertia term, which is smaller by 1/P^2
    rest = sp.simplify(2 * S * tau * slow ** 2 - 2 * P * slow * l / R - V - 2 * S * tau * slow ** 2)
    A = sp.Matrix([[K / R ** 2 - 2 * S * w ** 2, -K * l / R ** 2], [-K * l / R ** 2, K * l ** 2 / R ** 2 - 2 * mu * q ** 2 * w ** 2]])
    roots = [z for z in sp.solve(A.det(), w ** 2) if z != 0]
    return dict(product_of_roots_ratio_is_6=ratio == 6, slow_branch=rest == 0,
                stretching=len(roots) == 1 and sp.simplify(roots[0] - K / (2 * R ** 2) * (1 / S + l ** 2 / (mu * q ** 2))) == 0)


def time_law():
    """Linearisation of tau psi_tt - i g psi_t = -dF/dpsi* - m0^2 psi about psi = exp(-i Omega t) psi0."""
    O, g, t, a, b, nu, m0 = sp.symbols("Omega g t a b nu m0", real=True)
    psi = sp.exp(-sp.I * O * t) * (1 + e * (a * sp.exp(-sp.I * w * t) + b * sp.exp(sp.I * w * t)))
    lhs = sp.expand(sp.simplify((-tau * psi.diff(t, 2) + sp.I * g * psi.diff(t)) * sp.exp(sp.I * O * t)))
    zero = sp.simplify(lhs.coeff(e, 0) - (tau * O ** 2 + g * O)) == 0
    c = sp.expand(lhs.coeff(e, 1) - (tau * O ** 2 + g * O) * (a * sp.exp(-sp.I * w * t) + b * sp.exp(sp.I * w * t)))
    GG = g + 2 * tau * O
    want = (tau * w ** 2 + GG * w) * a * sp.exp(-sp.I * w * t) + (tau * w ** 2 - GG * w) * b * sp.exp(sp.I * w * t)
    return dict(multiplier=zero, only_G_enters=sp.simplify(c - want) == 0)


def checks():
    return {f"{f.__name__}.{k}": bool(v) for f in (frame_locked, circle_levels, bending, modes, time_law) for k, v in f().items()}


if __name__ == "__main__":
    r = checks()
    for k, v in r.items():
        print("PASS" if v else "FAIL", k)
    raise SystemExit(not all(r.values()))
