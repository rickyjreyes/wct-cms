"""H_gamma = -d^2/ds^2 + W(s) on closed curves: spectra, Rayleigh identity, density weights.  No CMS number is used here.

W = (2/3)(kappa^2+tau^2) for a unit vector field locked to the Frenet frame with equal weights on T, N, B.
"""
from __future__ import annotations

import numpy as np

HBARC = 0.1973269804  # GeV fm


def frame_weight(a, b, c, kappa, tau):
    """|dQ/ds|^2 for Q = aT + bN + cB with fixed real coefficients, a^2+b^2+c^2=1 (Frenet equations)."""
    return b * b * (kappa**2 + tau**2) + (a * kappa - c * tau) ** 2


def polarization_average(kind, kappa, tau):
    """Curvature term for the polarization assignments that occur for a spin-1 state."""
    basis = {"T": (1, 0, 0), "N": (0, 1, 0), "B": (0, 0, 1)}
    use = {"unpolarized": "TNB", "transverse": "NB", "longitudinal": "T"}[kind]
    return np.mean([frame_weight(*basis[k], kappa, tau) for k in use], axis=0)


def sample_curve(position, n=2048):
    """Arc length, kappa, tau of a smooth closed curve given on [0, 2 pi), resampled at equal arc length."""
    t = 2 * np.pi * np.arange(n) / n
    X = np.asarray(position(t), float)
    f = 1j * np.fft.fftfreq(n, 1 / n)
    d = lambda m: np.fft.ifft(f**m * np.fft.fft(X, axis=1), axis=1).real
    r1, r2, r3 = d(1), d(2), d(3)
    speed = np.linalg.norm(r1, axis=0)
    cross = np.cross(r1, r2, axis=0)
    norm = np.linalg.norm(cross, axis=0)
    kappa = norm / speed**3
    tau = np.einsum("ij,ij->j", cross, r3) / np.maximum(norm**2, 1e-300)
    h = np.fft.fft(speed) / n
    length = 2 * np.pi * h[0].real
    osc = np.where(f != 0, h / np.where(f != 0, f, 1), 0)
    s = h[0].real * t + (np.exp(np.outer(t, f)) @ osc).real
    s -= s[0]
    u = length * np.arange(n) / n
    period = lambda y: np.interp(u, np.r_[s, length], np.r_[y, y[0]])
    return u, length, period(kappa), period(tau)


def spectrum(length, W, levels=8, phase=0.0, vectors=False):
    """Lowest eigenvalues on a loop, W sampled at equal arc length.  phase = Bloch phase (0 periodic, pi antiperiodic)."""
    n = len(W)
    m = min(n // 4, 160)
    j = np.arange(-m, m + 1)
    w = np.fft.fft(W) / n
    H = w[(j[:, None] - j[None]) % n] + np.diag(((2 * np.pi * j + phase) / length) ** 2)
    val, vec = np.linalg.eigh(H)
    if not vectors:
        return val[:levels]
    s = length * np.arange(n) / n
    R = np.exp(1j * np.outer(s, (2 * np.pi * j + phase) / length)) @ vec[:, :levels]
    dR = np.exp(1j * np.outer(s, (2 * np.pi * j + phase) / length)) @ (1j * ((2 * np.pi * j + phase) / length)[:, None] * vec[:, :levels])
    return val[:levels], R, dR


def rayleigh(R, dR, W):
    """The density-weighted form of the manuscript: kinetic part and <W>_j with weight |R_j|^2, per level."""
    rho = np.abs(R) ** 2
    rho = rho / rho.sum(0)
    return (np.abs(dR) ** 2).sum(0) / (np.abs(R) ** 2).sum(0), (rho * W[:, None]).sum(0)


def frequency(l1, l2, beta=0.5, n=1):
    return 2 * np.pi * n / abs(beta * np.log(l2 / l1))


def circle_levels(w=2 / 3, count=40, shift=0.0):
    """lambda_m (2 pi/L)^-2 of a circle, m = shift, shift+1, ...; w = curvature weight.  Distinct levels only."""
    m = np.arange(count) + shift
    return m * m + w


def ellipse(e):
    b = np.sqrt(1 - e * e)
    return lambda t: np.array([np.cos(t), b * np.sin(t), 0 * t])


def torus_curve(p, q, ratio):
    return lambda t: np.array([(1 + ratio * np.cos(q * t)) * np.cos(p * t), (1 + ratio * np.cos(q * t)) * np.sin(p * t), ratio * np.sin(q * t)])
