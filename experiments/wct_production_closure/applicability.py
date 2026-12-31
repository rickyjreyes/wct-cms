"""Do the published limits apply to sigma, and what is left of the ring threshold when only energies below the cutoff are used?

limits     sigma (charge 1, singlet, stable) against the sleptons that OPAL and CMS used: same rate formula; other representations and charges for comparison
window     lower limit on m when only pair masses below E_U = k m are counted, same acceptance as inferred from the CMS number
threshold  2 M_n >= n E_U >= k n m (proved) and the sampled minimum under the same demand
floor      least 2 E/(n E_U) for couplings whose large rings do not buckle (s >= 0.1797)
error      size of the first correction to the sigma pair amplitude, s <r^2>/6 with <r^2> = (l - 1)/(16 pi^2 2 F^2), for l - 1 = 1 and 15 (15 is QCD)
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import rates
from cutoff_window import least, reach
from energy_bound import pair_floor
from production_checks import window

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production"


def limits(p):
    fb = lambda rs, m, **k: 1e3 * rates.pp(p, rs, m, n=60, **k)
    base = fb(13000., 515.)
    solve = lambda f: float(brentq(lambda m: f(m) - base, 100., 1500., xtol=.5))
    return dict(opal=dict(energy=206.6, m=98., sigma_pb=float(rates.ee(206.6, 98.)), photon_only_pb=float(rates.ee(206.6, 98., photon_only=True)), published_limit_pb=[.005, .028]),
                cms=dict(m=515., leading_order_fb=base, photon_only=solve(lambda m: fb(13000., m, photon_only=True)), charge_2=solve(lambda m: 4 * fb(13000., m)), charge_two_thirds=solve(lambda m: fb(13000., m) * 4 / 9), charge_one_third=solve(lambda m: fb(13000., m) / 9)))


def main(out, pdf):
    p = rates.PDF(pdf)
    lim = limits(p)
    base = rates.pp(p, 13000., 510., n=60)
    P = [x for f in sorted((A / "theory").glob("region_*.json")) for x in json.loads(f.read_text()) if x["B"] > 0]
    rows = []
    for k in (2.5, 3., 4., 5., 6.):
        ms = np.array([250., 350., 430., 480., 510.])
        y = [rates.pp(p, 13000., m, n=60) * window(p, 13000., m, (k,), 60)[str(k)] for m in ms]
        m = float(np.exp(np.interp(-np.log(base), -np.log(y), np.log(ms))))
        smp = min(least(x, k)["mass_over_quantum"] for x in P)
        rows.append(dict(k=k, share=window(p, 13000., 510., (k,), 60)[str(k)], m_limit=m, largest_beta=(1 - 4 / k ** 2) ** .5, proved_threshold_per_turn=k * m, sampled_threshold_per_turn=2 * smp * m, sampled=smp))
    e = [dict(cutoff_over_m=k, amplitude={str(l): float(4 / k ** 2 * 81. * l / (6 * 16 * np.pi ** 2 * 2)) for l in (1, 15)}) for k in (2., 3., 4., 6.)]      # at pair threshold, E_U = 9 F
    s0 = .1797
    c0 = brentq(lambda c: s0 / c - reach(c) ** 2 / 2, 1e-3, .05)      # smallest c with s >= s0 and m_V < E_U
    cs = np.geomspace(c0, 50, 4000)
    r = dict(limits=lim, rows=rows, first_correction=e, floor=dict(s=s0, c_least=float(c0), least=float(min(pair_floor(c)[0] for c in cs))))
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1))
