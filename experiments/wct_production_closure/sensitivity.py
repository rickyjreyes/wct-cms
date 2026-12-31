"""What colliders can say, with rates that follow from the action (statistics frozen in Protocol G).

1. Reach for the wave's own quantum: mass excluded at 95% or found at 5 sigma, for each machine, with the frozen counting rule.
   Acceptance: the one number not computed here. For hadron machines it is inferred from the published CMS limit (0.51 to 0.52 TeV with 101 fb^-1 at 13 TeV,
   arXiv:2410.09164): three expected events there give 0.16. Shown for 0.15, 0.3 and 0.6. Lepton machines: 0.5 and 0.9.
2. Ring pairs: threshold, and a ceiling on the yield that needs no form factor: one photon or Z carries J = 1, so unitarity limits every such channel to
   sigma <= 6 pi/s for unpolarised leptons and 2 pi/(3 s) for quarks after the colour average.
3. The earlier 5 sigma projections, reassessed.
Two-photon production has no such ceiling (every J contributes); only its threshold is used.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import norm, poisson

from rates import GEV2_PB, MACHINES, PDF, QUARK, ee, pp

K = dict(pp=1.2, ee=1.)
ERR = dict(pp=.15, ee=.05)
FIVE = 2.867e-7
WINDOWS = 12
FLOOR = 3.5                                                           # frozen: M_n >= 3.5 n m
LIMIT = 510.                                                          # GeV, published lower limit on m (unit charge, singlet)


def p_background(n, b, sb):
    """P(N >= n) for a Poisson count whose mean is b +- sb (Gaussian, cut at zero)."""
    if n <= 0:
        return 1.
    x = np.linspace(max(b - 6 * sb, 0), b + 6 * sb, 801)
    w = np.exp(-(x - b) ** 2 / 2 / sb ** 2)
    return float((w * poisson.sf(n - 1, x)).sum() / w.sum())


def events_for_claim(b, sb):
    """Signal events for a median 5 sigma claim after the trial factor: the median count of Poisson(b + s) must pass."""
    n = next(k for k in range(1, 400) if p_background(k, b, sb) * WINDOWS < FIVE)
    return n, brentq(lambda s: poisson.sf(n - 1, b + s) - .5, 1e-6, 500)


def events_for_exclusion(b, sb, err):
    """Expected signal excluded at CLs = 0.05 when the count equals the median background, signal error folded in."""
    n = int(poisson.median(b))

    def cls(s):
        e = np.linspace(-3, 3, 61)
        w = np.exp(-e ** 2 / 2)
        x = np.maximum(b + sb * e, 0)
        top = sum(wi * np.average(poisson.cdf(n, x + s * max(1 + err * ei, 0)), weights=w) for ei, wi in zip(e, w)) / w.sum()
        return top / np.average(poisson.cdf(n, x), weights=w)
    return brentq(lambda s: cls(s) - .05, .5, 500)


def reach(kind, rs, L, need, eps, pdf):
    f = (lambda m: K[kind] * 1e3 * pp(pdf, rs, m, n=60)) if kind == "pp" else (lambda m: 1e3 * float(ee(rs, m)))
    g = lambda m: f(m) * L * eps - need
    top = rs / 2 * .9999
    lo = 50.
    if g(lo) < 0:
        return None
    if kind == "ee":
        return float(brentq(g, lo, top)) if g(top) < 0 else top
    ms = np.geomspace(lo, min(top, 25000.), 40)
    i = next(i for i, m in enumerate(ms) if g(m) < 0)
    return float(brentq(g, ms[i - 1], ms[i], xtol=1.))


def ceiling_pp(pdf, rs, floor, n=300):
    """fb. Unitarity ceiling on one-boson production of a pair above the invariant mass 'floor'."""
    S, t0 = rs ** 2, (floor / rs) ** 2
    if t0 >= 1:
        return 0.
    u, w = np.polynomial.legendre.leggauss(n)
    out = 0.
    for a, wa in zip(np.log(t0) * (1 - (u + 1) / 2), w * -np.log(t0) / 2):
        y = -a / 2 * u
        x1, x2 = np.minimum(np.exp(a / 2 + y), .999999), np.minimum(np.exp(a / 2 - y), .999999)
        M = rs * np.exp(a / 2)
        Q = min(M, pdf.part[-1][1])
        lum = sum(pdf(f, x1, Q) * pdf(-f, x2, Q) + pdf(-f, x1, Q) * pdf(f, x2, Q) for f in QUARK)
        out += wa * float((w * -a / 2 * lum).sum()) * 2 * np.pi / (3 * M ** 2)
    return 1e3 * GEV2_PB * out


def main(out, *pdfs):
    P = [PDF(p) for p in pdfs]
    r = dict(pdf={p.name: p.sha for p in P}, acceptance={}, claim={}, reach=[], rings=[], earlier={})
    # acceptance implied by the published limit
    for m in (510., 520.):
        s = K["pp"] * 1e3 * pp(P[0], 13000., m, n=70)
        r["acceptance"][str(int(m))] = dict(fb=s, pairs=s * 101, acceptance=events_for_exclusion(.5, .25, .15) / (s * 101))
    for b in (.1, .5, 3.):
        n, s = events_for_claim(b, .5 * b)
        r["claim"][str(b)] = dict(count=n, signal=s, exclusion=events_for_exclusion(b, .5 * b, .15), exclusion_lepton=events_for_exclusion(b, .5 * b, .05))
    for name, kind, rs, L in MACHINES:
        row = dict(machine=name, energy=rs, luminosity=L)
        for eps in ((.15, .3, .6) if kind == "pp" else (.5, .9)):
            c = r["claim"]["0.5"]
            row[str(eps)] = dict(excluded=reach(kind, rs, L, c["exclusion" if kind == "pp" else "exclusion_lepton"], eps, P[0]), found=reach(kind, rs, L, c["signal"], eps, P[0]))
        r["reach"].append(row)
        # rings
        rows = []
        for n in range(1, 13):
            thr = 2 * n * FLOOR * LIMIT
            if thr >= rs:
                break
            sig = ceiling_pp(P[0], rs, thr) if kind == "pp" else 1e3 * GEV2_PB * 6 * np.pi / rs ** 2
            rows.append(dict(n=n, threshold=thr, ceiling_fb=sig, ceiling_pairs=sig * L, other_pdf=[ceiling_pp(q, rs, thr) * L for q in P[1:]] if kind == "pp" else []))
        r["rings"].append(dict(machine=name, rows=rows, largest_n=len(rows)))
    # earlier projections: the ring mass that a machine can pair produce, turned into the mass of the charged quantum that must exist with it
    for name, rs in (("FCC-ee 365", 365.), ("LHC Run 2+3", 13600.)):
        r["earlier"][name] = [dict(n=n, quantum_below=rs / 2 / (FLOOR * n), allowed=bool(rs / 2 / (FLOOR * n) > LIMIT)) for n in (1, 2, 3, 4, 6, 8, 10)]
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:])
    print(r["acceptance"], json.dumps(r["claim"]))
    for x in r["reach"]:
        print({k: ({a: v and round(v) for a, v in q.items()} if isinstance(q, dict) else q) for k, q in x.items()})
    for x in r["rings"]:
        print(x["machine"], [(q["n"], round(q["threshold"]), "%.2g fb" % q["ceiling_fb"], "%.2g" % q["ceiling_pairs"], ["%.2g" % v for v in q["other_pdf"]]) for q in x["rows"]])
    print(r["earlier"])
