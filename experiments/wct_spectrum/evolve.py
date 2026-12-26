"""Three-dimensional nonlinear evolution of a wound ring.   python evolve.py [AMPLITUDE] [H]     (about 90 s)

psi_tt = -(dF/dpsi* + m0^2 psi), time unit from tau = 1, no net charge. The ring starts at rest, displaced out of its plane by
AMPLITUDE (cos 2 phi + cos 3 phi). The two frequencies are read from the motion and compared with the second variation."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.fft import fftfreq, fftn, ifftn
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/wct_closure"))
from filament import ring  # noqa: E402

OUT = ROOT / "audit/2026-12-26-spectrum/theory"


def grid_state(s, v, n, h, amp, half=14.):
    """The section interpolated with its own sinc functions to a periodic box, with the displacement applied."""
    U = v / np.sqrt(s.r)
    N, Nz = 2 * int(np.ceil((s.R0 + half) / h)), 2 * int(np.ceil((half + 1) / h))
    x, z = (np.arange(N) - N / 2 + .5) * h, (np.arange(Nz) - Nz / 2 + .5) * h
    X, Y = np.meshgrid(x, x, indexing="ij")
    r, f = np.hypot(X, Y).ravel(), np.arctan2(Y, X).ravel()
    F = np.zeros((len(s.x), len(s.z)))
    F.ravel()[s.keep] = U
    F = np.c_[F[:, ::-1], F]
    zz = np.r_[-s.z[::-1], s.z]
    a = np.sinc((r[:, None] - s.R0 - s.x[None]) / s.h) @ F              # (points, z nodes)
    shift = amp * (np.cos(2 * f) + np.cos(3 * f))
    out = np.empty((len(r), Nz))
    for j in range(Nz):
        out[:, j] = (a * np.sinc((z[j] - shift[:, None] - zz[None]) / s.h)).sum(1)
    return x, z, (out * np.exp(1j * n * f)[:, None]).reshape(N, N, Nz), f.reshape(N, N)


def main(amp=.3, h=1., n=14, T=None, kmax=2.4):
    import os
    T = float(os.environ.get("T", 0)) or T
    A, b = 4., .1
    s, v, o = ring(A, b, n, 998., 11.166)
    x, z, psi, f = grid_state(s, v, n, h, amp)
    m2 = -o["nu"]
    k = [2 * np.pi * fftfreq(m, h) for m in psi.shape]
    K2 = k[0][:, None, None] ** 2 + k[1][None, :, None] ** 2 + k[2][None, None] ** 2
    cut = (K2 < min(kmax, .95 * np.pi / h) ** 2).astype(float)
    dv = h ** 3
    lin = 2 * K2 - m2 - K2 * K2                                         # -(linear part): -k^4 + 2k^2 - m0^2
    def lap(q): return ifftn(-K2 * q, workers=2)
    def force(q):
        psi, l = ifftn(q, workers=2), lap(q)
        rho = abs(psi) ** 2
        w = 1 / (1 + rho)
        a = fftn(A * w * l, workers=2)
        c = fftn((A * w * w * abs(l) ** 2 - b * rho) * psi, workers=2)
        return cut * (lin * q + K2 * a + c), psi, l, rho, w
    q = cut * fftn(psi, workers=2)
    vel = np.zeros_like(q)
    V = psi.size
    kk = min(kmax, .95 * np.pi / h)
    dt = 1.7 / np.sqrt((1 + A) * kk ** 4)
    T = T or 2.2 * 2 * np.pi / .0239
    steps = int(T / dt)
    a, psi, l, rho, w = force(q)
    rec = []
    E2, E3 = np.exp(-2j * f)[:, :, None], np.exp(-3j * f)[:, :, None]
    def energy():
        pot = float(((1 + A * w) * abs(l) ** 2 + b / 2 * rho ** 2 + m2 * rho).sum() * dv - 2 * (K2 * abs(q) ** 2).sum() * dv / V)
        return pot, float((abs(vel) ** 2).sum() * dv / V)
    e0 = energy()
    M0 = rho.sum()
    t0 = time.time()
    for i in range(steps):
        half = vel + .5 * dt * a
        q = q + dt * half
        a, psi, l, rho, w = force(q)
        vel = half + .5 * dt * a
        if i % 80 == 0:
            zr = rho * z
            vt = ifftn(vel, workers=2)
            rec.append([(i + 1) * dt, 2 * (zr * E2).sum().real / M0, 2 * (zr * E3).sum().real / M0, rho.sum() / M0, 2 * float((psi.conj() * vt).imag.sum()) * dv, sum(energy())])
    r = np.array(rec)
    fit = {}
    for j, p, w0 in ((1, 2, .0239), (2, 3, .0522)):
        g = lambda c: c[0] * np.cos(c[1] * r[:, 0]) + c[2] - r[:, j]
        y = least_squares(g, [amp, w0, 0], x_scale=[amp, .001, amp])
        fit[p] = dict(omega=float(y.x[1]), amplitude=float(y.x[0]), rms=float(np.sqrt(np.mean(y.fun ** 2))))
    out = dict(n=n, h=h, amplitude=amp, dt=dt, time=T, steps=steps, box=list(psi.shape), start_energy=sum(e0), fit=fit, ratio=fit[3]["omega"] / fit[2]["omega"],
               energy_drift=float(np.ptp(r[:, 5]) / abs(r[0, 5])), norm_range=[float(r[:, 3].min()), float(r[:, 3].max())], charge_max=float(abs(r[:, 4]).max() / (M0 * dv)), seconds=time.time() - t0)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"evolution_{amp:g}_{h:g}.json").write_text(json.dumps(out, indent=1) + "\n")
    np.savetxt(OUT / f"evolution_{amp:g}_{h:g}.csv", r[:, :4], delimiter=",", header="time,zeta2,zeta3,norm", fmt="%.6g", comments="")
    print(json.dumps(out))


if __name__ == "__main__":
    main(*[float(x) for x in sys.argv[1:]])
