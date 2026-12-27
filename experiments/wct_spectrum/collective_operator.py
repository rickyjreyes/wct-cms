"""The complete low-energy operator of a wound ring: two displacements, phase and density, with the general time law.

Curve r = R + xi(phi,t), z = zeta(phi,t); phase n phi + chi(phi,t); density mu + m per length. Slow Lagrangian per angle
  L = tau [S (xi_t^2 + zeta_t^2) + mu chi_t^2 + Sm m_t^2] R  -  G [(m R + mu xi) chi_t]  +  P (xi_t xi' + zeta_t zeta')
      - [g(mu+m, q) + B(mu+m, q) kappa^2/2] ds/dphi,          g = e - nu mu,  P = G mu q
Everything is derived from this by `derive()`; `modes()` solves the resulting quadratic eigenproblem.
"""
import numpy as np
import scipy.linalg as la


def derive():
    """Second variation of the energy, field by field, as functions of the mode number p. Returns sympy matrices (stiffness)."""
    import sympy as sp
    f, e, R, B, q, n, p = sp.symbols("phi epsilon R B q n p", positive=True)
    gm, gq, gmm, gmq, gqq = sp.symbols("g_m g_q g_mm g_mq g_qq")
    X, C, M, Z = (sp.Function(k)(f) for k in ("X", "C", "M", "Z"))
    def second(V):
        """Fourier form of the quadratic part: field -> amplitude * exp(i p phi)."""
        V2 = sp.expand(sp.series(V, e, 0, 3).removeO().coeff(e, 2))
        F = [X, C, M, Z]
        jet = [[sp.Derivative(x, (f, k)) if k else x for k in range(3)] for x in F]
        s = [[sp.Symbol(f"j{i}{k}") for k in range(3)] for i in range(4)]
        for i in range(4):
            for k in (2, 1, 0):
                V2 = V2.subs(jet[i][k], s[i][k])
        H = sp.zeros(4)
        for i in range(4):
            for j in range(4):
                H[i, j] = sp.simplify(sum(sp.diff(V2, s[i][a], s[j][b]) * (-sp.I * p) ** a * (sp.I * p) ** b for a in range(3) for b in range(3)))
        return H
    r = R + e * X
    c = [r * sp.cos(f), r * sp.sin(f), e * Z]
    d1, d2 = [sp.diff(x, f) for x in c], [sp.diff(x, f, 2) for x in c]
    s2 = sp.expand(sp.trigsimp(sp.expand(sum(x * x for x in d1))))
    cr = [d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0]]
    k2 = sp.trigsimp(sp.expand(sum(x * x for x in cr))) / s2 ** 3
    ds = sp.sqrt(s2)
    Q = (n + e * sp.diff(C, f)) / ds
    g0 = sp.Symbol("g0")
    dq, dm = Q - n / R, e * M
    g = g0 + gm * dm + gq * dq + gmm * dm ** 2 / 2 + gmq * dm * dq + gqq * dq ** 2 / 2
    Bm, Bq = sp.symbols("B_m B_q")
    H = second((g + (B + Bm * dm + Bq * dq) * k2 / 2) * ds)
    # equilibrium: density and radius are free, d/dmu = 0 and d/dR = 0 at fixed n
    H = H.subs({gm: -Bm / (2 * R ** 2), g0: (n / R) * (gq + Bq / (2 * R ** 2)) + B / (2 * R ** 2)}).subs(n, q * R)
    return H.applyfunc(sp.factor), dict(p=p, R=R, B=B, q=q, gq=gq, gmm=gmm, gmq=gmq, gqq=gqq, Bm=Bm, Bq=Bq)


def stiffness(c, R, p, coupled=True):
    """Same matrices as numbers: in-plane block (xi, chi, m) and the out-of-plane number, per unit angle, for V = z^+ H z / 2."""
    B, q, gmm, gmq, gqq = (c[k] for k in ("B", "q", "gmm", "gmq", "gqq"))
    Bm, Bq = (c["Bm"], c["Bq"]) if coupled else (0., 0.)
    j = p * p - 1
    xx = (B * j * j - 2 * Bq * q * j) / R ** 3 + q * q * gqq / R
    xc = 1j * p * (Bq * j / R ** 3 - q * gqq / R)
    xm = Bm * j / R ** 2 - q * gmq
    H = np.array([[xx, xc, xm], [np.conj(xc), p * p * gqq / R, -1j * p * gmq], [xm, 1j * p * gmq, R * gmm]])
    return H, B * p * p * (p * p - 1) / R ** 3


def modes(c, R, p, G=0., tau=1., coupled=True):
    """All frequencies of mode number p. z ~ exp(i(p phi - w t)). In-plane 6, out-of-plane 2."""
    S, mu, q, Sm = (c[k] for k in ("S", "mu", "q", "Sm"))
    H, h = stiffness(c, R, p, coupled)
    P = G * mu * q
    K = 2 * tau * R * np.diag([S, mu, Sm]).astype(complex)
    # first order terms: -G (m R + mu xi) chi_t  and  P xi_t xi'
    W = np.array([[-2 * P * p, 1j * G * mu, 0], [-1j * G * mu, 0, -1j * G * R], [0, 1j * G * R, 0]], complex)
    # Euler-Lagrange: (w^2 K + w W - H) z = 0
    O, I = np.zeros((3, 3)), np.eye(3)
    w = la.eigvals(np.block([[O, I], [la.solve(K, H), -la.solve(K, W)]]))
    a, b = tau * 2 * S * R, -2 * P * p
    d = np.sqrt(b * b + 4 * a * h + 0j)
    return w[np.argsort(abs(w))], np.array([(-b + d) / 2 / a, (-b - d) / 2 / a])


if __name__ == "__main__":
    import sympy as sp
    H, y = derive()
    sp.pprint(H)
