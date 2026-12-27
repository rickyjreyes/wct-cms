"""Loading, historical residuals and frequency scans.  The historical fit is imported, never re-implemented."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "experiments/cms_audit")]

from cms_wct.background import make_histogram, robust_smooth_background  # noqa: E402
from models import MASKS, OMEGA, PHASE, deviance, eligible, fit_model, locked, poisson_fit  # noqa: E402,F401

LOW, HIGH, BINS = 2.0, 120.0, 350
BASE = ROOT / "audit/2026-09-06/baseline"


def masses(label):
    with np.load(BASE / f"{label}_masses.npz") as z:
        return np.concatenate([z[k].ravel() for k in z.files]) if len(z.files) == 1 else z[[k for k in z.files if "mass" in k][0]]


def histogram(m, lo=LOW, hi=HIGH, bins=BINS):
    counts, edges, centers = make_histogram(np.asarray(m), lo, hi, bins, True)
    return centers, counts, np.diff(edges)


def residual(centers, counts, degree=7, minimum=5.0):
    """Historical robust Chebyshev fit in ln m; Pearson residual in the scored bins"""
    B, _ = robust_smooth_background(centers, counts, degree=degree, excluded_windows=MASKS)
    keep = eligible(centers) & (B >= minimum)
    return np.log(centers[keep]), (counts[keep] - B[keep]) / np.sqrt(np.maximum(B[keep], 1.0)), B, keep


def scan(x, r, k):
    """Free-phase gain in the sum of squares, constant fitted, for every k"""
    r = r - r.mean()
    c, s = np.cos(np.outer(k, x)), np.sin(np.outer(k, x))
    c, s = c - c.mean(1, keepdims=True), s - s.mean(1, keepdims=True)
    a, b, d = (c * c).sum(1), (c * s).sum(1), (s * s).sum(1)
    u, v = c @ r, s @ r
    det = a * d - b * b
    return (d * u * u - 2 * b * u * v + a * v * v) / det, np.arctan2((a * v - b * u) / det, (d * u - b * v) / det)


def best_k(x, r, lo=2.0, hi=20.0, step=0.01):
    k = np.arange(lo, hi, step)
    q, ph = scan(x, r, k)
    i = int(np.argmax(q))
    return float(k[i]), float(q[i]), float(ph[i])
