"""Real spherical states and the only geometric ladder of the theory.   python ladder.py   (about 60 s)

Near the threshold the free operator (1+A)(k^2-kc^2)^2, kc^2 = 1/(1+A), is minimal on a sphere |k| = kc, so every angular momentum
l has a bound state. Its distance from the threshold is eps_l = (kc^2 I_l)^2 with I_l = int V(r) j_l(kc r)^2 r^2 dr. The state decays as
exp(i kb r), (1+A) kb^4 - 2 kb^2 + m0^2 = 0, hence V ~ exp(-2 Im(kb) r) and
   int exp(-a r) J_{l+1/2}(kc r)^2 dr = Q_l(1 + a^2/2kc^2)/(pi kc) ~ exp(-l theta),   cosh(theta) = 1 + a^2/2kc^2 = m0 sqrt(1+A).
So eps_{l+1}/eps_l -> exp(-2 theta): a geometric sequence, but in distance from the threshold and with spin l."""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as la
from scipy.special import spherical_jn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/wct_closure"))
from filament import sinc2  # noqa: E402

OUT = ROOT / "audit/2026-12-26-spectrum/theory"


class Ball:
    """Real spherical state psi = w(r)/r. Grid functions are odd or even in r, so the origin needs no boundary condition."""
    def __init__(s,A,b,L=60.,h=.5):
        N=int(L/h); s.A,s.b,s.h=A,b,h; s.r=(np.arange(N)+.5)*h; D=sinc2(2*N,h); a,c=D[N:,N:],D[N:,:N][:,::-1]; s.D=[a-c,a+c]                                                  # r times a function of even l is odd in r
        s.dv=4*np.pi*h
    def lap(s,l):
        L=s.D[l%2].copy(); L[np.diag_indices_from(L)]-=l*(l+1)/s.r**2; return L
    def slope(s,w,L):
        u=w/s.r; rho=u*u; l=L@w; W=1/(1+rho)
        E=((1+s.A*W)*l*l+2*w*l+s.b/2*rho*w*w).sum()*s.dv
        return E, L@((1+s.A*W)*l)+2*l-s.A*W*W*l*l/s.r**2*w+s.b*rho*w
    def second(s,w,nu,l):
        """Second variation for real (amplitude) and imaginary (phase) changes of angular momentum l."""
        L0,L=s.lap(0),s.lap(l); U,V=w/s.r,(L0@w)/s.r; W=1/(1+U*U)
        c,e=-s.A*W*W*U*V,2*s.A*W**3*U*U*V*V+s.b*U*U; d=-nu-s.A*W*W*V*V+s.b*U*U
        M=(L*(1+s.A*W))@L+2*L; M[np.diag_indices_from(M)]+=d
        X=M+2*(c[:,None]*L+L*c); X[np.diag_indices_from(X)]+=2*e
        return X,M
    def solve(s,w,M=None,nu=None):
        L=s.lap(0)
        for i in range(80):
            E,G=s.slope(w,L)
            if M: nu=w@G/(w@w)
            R=G-nu*w; res=np.sqrt(R@R/(w@w))
            if res<1e-11: break
            J=s.second(w,nu,0)[0]
            if M: d=la.solve(np.block([[J,-w[:,None]],[-w[None],np.zeros((1,1))]]),np.r_[-R,(w@w-M/s.dv)/2])[:-1]
            else: d=la.solve(J,-R)
            w=w+d*min(1,.3*np.sqrt(w@w/(d@d)))
        return w,dict(E=E,M=w@w*s.dv,nu=nu,res=res,i=i)
    def relax(s,M,w=None,steps=3000,tol=1e-4):
        L=s.lap(0); Q=L+np.eye(len(L))/(1+s.A); T=la.cho_factor((1+s.A/2)*Q@Q+.3*np.eye(len(L)))
        w=s.r*np.sin(.5*s.r)/s.r*np.exp(-s.r**2/200) if w is None else w
        w=w*np.sqrt(M/(w@w*s.dv)); E,G=s.slope(w,L)
        for i in range(steps):
            nu=w@G/(w@w); R=G-nu*w
            if np.sqrt(R@R/(w@w))<tol: break
            d,t=-la.cho_solve(T,R),1.
            while t>1e-9:
                y=w+t*d; y*=np.sqrt(M/(y@y*s.dv)); Ey,Gy=s.slope(y,L)
                if Ey<E: break
                t/=2
            w,E,G=y,Ey,Gy
        return w

def low(H, k=1): return la.eigh(H, eigvals_only=True, subset_by_index=[0, k - 1])


def shell(s, w, l):
    """I_l for amplitude and phase modes."""
    kc2 = 1 / (1 + s.A)
    U, V = w / s.r, (s.lap(0) @ w) / s.r
    W = 1 / (1 + U * U)
    f = (s.r * spherical_jn(l, kc2 ** .5 * s.r)) ** 2 * s.h
    y = s.A * (W - 1) * kc2 ** 2 - s.A * W * W * V * V + s.b * U * U
    x = y + 4 * s.A * W * W * U * V * kc2 + 4 * s.A * W ** 3 * U * U * V * V + 2 * s.b * U * U
    return float(f @ x), float(f @ y)


def family(A=4., b=.1):
    """Balls against norm: multiplier, rest energy and lowest modes."""
    s, out = Ball(A, b, L=60, h=.6), []
    for M in (380., 500., 600., 700., 800., 850.):
        w, o = s.solve(s.relax(M), M)
        m2 = -o["nu"]
        modes = [[float(low(H)[0]) for H in s.second(w, o["nu"], l)] for l in range(5)]
        th = float(np.arccosh(((1 + A) * m2) ** .5))
        out.append(dict(M=M, m0sq=m2, E0=float(o["E"] + m2 * M), threshold=m2 - 1 / (1 + A), theta=th, ladder_k=np.pi / th, amplitude=[x[0] for x in modes], phase=[x[1] for x in modes]))
    return out


def tower(A=4., b=.1, M=600.):
    s = Ball(A, b, L=60, h=.6)
    w, o = s.solve(s.relax(M), M)
    th = float(np.arccosh(((1 + A) * -o["nu"]) ** .5))
    d = Ball(A, b, L=900, h=.75)                                       # weakly bound states are long
    v = np.interp(d.r, s.r, w, right=0.)
    v, p = d.solve(v, nu=o["nu"])
    thr = -p["nu"] - 1 / (1 + A)
    direct = []
    for l in range(1, 7):
        direct.append([float(thr - low(H)[0]) for H in d.second(v, p["nu"], l)])
    t = Ball(A, b, L=240, h=.6)
    u, p = t.solve(np.interp(t.r, s.r, w, right=0.), nu=o["nu"])
    I = np.array([shell(t, u, l) for l in range(0, 61)])
    return dict(M=M, m0sq=-o["nu"], theta=th, direct=direct, shell=((I / (1 + A)) ** 2).tolist(), signs=[int(np.sign(I[1:, j]).sum()) for j in (0, 1)])


def main():
    r = dict(family=family(), tower=tower())
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "ladder.json").write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    r = main()["tower"]
    e = np.array(r["shell"])
    print("direct", np.array(r["direct"]), "shell", e[1:7], r["signs"])
    l = np.arange(61)
    for j in (0, 1):
        g = np.log(e[:-1, j] / e[1:, j])
        for a in (5, 10, 20, 30, 40, 50):
            print(j, a, g[a], "less power law 3/l", g[a] - 3 * np.log((a + 1.5) / (a + .5)), "2 theta", 2 * r["theta"])
