"""Can the wave kernel (1+A) k^4 - 2 k^2 + m0^2 belong to a relativistic vacuum?  No.  Inside a charged medium?  Yes.

Vacuum. For a Lorentz-invariant theory with positive norms the static response of any scalar field is D(k) = int dmu2 s(mu2)/(k^2 + mu2), s >= 0,
which falls with k at every k. So the energy cost 1/D(k) rises with k and is least at k = 0. The kernel above is least at k^2 = 1/(1+A).
Hidden heavy fields do not help: integrating them out keeps s >= 0.
Medium. A field of density n0 with attraction and a repulsive vector field of mass Mv has, for changes of density, the static cost
   K(k) = k^2 + m2 + g2/(k^2 + M^2),   g2 = 8 w^2 e^2 f0^2,   M^2 = Mv^2 + 2 e^2 f0^2,
with the plus sign because like charges repel. It is least at k0^2 = sqrt(g2) - M^2 when g2 > M^4, where K = K0 + (k^2 - k0^2)^2/sqrt(g2) + ...
The background charge (w f0 != 0) singles out a frame, which is why the vacuum theorem does not apply.
"""
import json
import sys

import numpy as np
import sympy as sy


def wct(k2, A, m0sq):
    return (1 + A) * k2 ** 2 - 2 * k2 + m0sq


def excess(A, m0sq):
    """Largest response over the response at k = 0. A relativistic vacuum gives at most 1."""
    return m0sq / (m0sq - 1 / (1 + A))


def least_error(A, m0sq):
    """No falling response can come closer than this to the kernel's response at both k = 0 and k = kc, in relative terms."""
    e = excess(A, m0sq)
    return (e - 1) / (e + 1)


def poles(A, m0sq):
    """Partial fractions of 1/kernel in k^2: with the time dependence of a covariant action one of two real poles has negative norm."""
    r = np.roots([(1 + A), -2, m0sq])
    return r, [1 / ((1 + A) * (r[0] - r[1])), 1 / ((1 + A) * (r[1] - r[0]))]


def medium():
    """Scalar f exp(-i w t) with charge e under a massive vector field: static quadratic cost of (df, dA0) and the kernel left for df."""
    f, a = sy.symbols("f a", real=True)
    w, e, f0, Mv, U2 = sy.symbols("w e f0 Mv U2", positive=True)
    x = sy.symbols("x", positive=True)
    # -L to second order in static changes; the background A0 is absorbed in w
    L2 = sy.expand(((w + e * a) ** 2 * (f0 + f) ** 2))
    second = sum(L2.coeff(a, i).coeff(f, 2 - i) * a ** i * f ** (2 - i) for i in range(3))
    cost = (x + U2 + w ** 2) * f ** 2 - second - (x + Mv ** 2) * a ** 2 / 2          # U2 = curvature of V_eff - w^2
    sol = sy.solve(sy.diff(cost, a), a)[0]
    K = sy.simplify(cost.subs(a, sol) / f ** 2)
    M2 = Mv ** 2 + 2 * e ** 2 * f0 ** 2
    g2 = 8 * w ** 2 * e ** 2 * f0 ** 2
    claim = x + U2 + g2 / (x + M2)
    g, M, m = sy.symbols("g M m", positive=True)
    k0 = g - M ** 2                                                                 # g = sqrt(g2)
    Kx = x + m + g ** 2 / (x + M ** 2)
    curv = sy.simplify(sy.diff(Kx, x, 2).subs(x, k0) / 2)
    return dict(kernel=sy.simplify(K - claim), least=sy.simplify(sy.diff(Kx, x).subs(x, k0)), value=sy.simplify(Kx.subs(x, k0)), quartic=curv)


def main(out):
    rows = []
    for A, m0sq in ((4., .3726), (4., .3625), (1., .6502), (4., .24)):
        r, res = poles(A, m0sq)
        rows.append(dict(A=A, m0sq=m0sq, response_excess=excess(A, m0sq), least_error=least_error(A, m0sq), k2_roots=[[z.real, z.imag] for z in r], residues=[[z.real, z.imag] for z in np.array(res, complex)]))
    m = {k: str(v) for k, v in medium().items()}
    r = dict(vacuum=rows, medium=m)
    open(out, "w").write(json.dumps(r, indent=1, default=float) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=1))
