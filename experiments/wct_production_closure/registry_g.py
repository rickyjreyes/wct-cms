"""Numbers frozen by Protocol G: predictions of the thin-ring formulas for the coupled solver, and the prospective collider statements."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

from loop_field import levels

ROOT = Path(__file__).resolve().parents[2]


def log_ratio_shift(x):
    row, _ = levels(3)
    w = {k: float(v[0]) + x * float(v[1]) for k, v in row.items()}
    w0 = {k: float(v[0]) for k, v in row.items()}
    return {k: .5 * (np.log(w[k] / w["2+"]) - np.log(w0[k] / w0["2+"])) for k in ("2-", "3-", "3+")}


def main(out, rates):
    t = json.load(open(rates))["table"]
    pick = {str(int(r["m"])): {k: round(r[k]["fb"] * (1.2 if "HC" in k or k == "FCC-hh" else 1.), 5) for k in r if k != "m"} for r in t if r["m"] in (500., 600., 800., 1000., 1500., 2000.)}
    _, rules = levels(5)
    r = dict(
        protocol="G", date="2026-12-31",
        numerical={
            "G1": dict(what="shift of ln E(level)/E(2+) when the charge is switched on, coupled solver, extrapolated in 1/n^2 from n = 10, 14, 20", s=1., m2=.1, h=.2,
                       predicted={str(x): log_ratio_shift(x) for x in (1., 3.)}, accept="extrapolated measured/predicted within 5% of 1 for all six"),
            "G2": dict(what="residuals r+ = 1 - (13.2 E(2-)^2 - 12 E(2+)^2)/E(3+)^2 and r- = 1 - (9.6 E(2-)^2 - 8 E(2+)^2)/E(3-)^2", accept="|value extrapolated to n = infinity| < 0.02 at x = 0, 1, 3; |r(x) - r(0)| < 0.02 at n = 14"),
            "G3": dict(what="symmetry modes with the photon field", accept="|omega^2| < 2% of omega^2(2+) at n = 10; gauge directions flat to 1e-6"),
            "G4": dict(what="as G1 at s = 1, m2 = 1, n = 10 and 14, x = 1", predicted=log_ratio_shift(1.), accept="within 10%"),
            "G5": dict(what="second variation in every angular sector, n = 6 and 10, without charge and at x = 1", accept="only symmetry modes at or below zero for p < p0, and B + 2 p0 C >= 0, which covers all p >= p0"),
            "G6a": dict(what="3D time evolution, n = 6, h = 0.25, displacement 5% of R, p = 2 in and out of the plane, time 300", accept="frequency within 8% of the linear lattice value"),
            "G6b": dict(what="random kick with 1% and 3% of the rest energy, time 300", accept="ring never cut (gap = 0), degree changes by less than 0.1, energy conserved to 1e-4 without sponge"),
            "G6c": dict(what="kick with 10%, displacement 30% of R", accept="no prediction; outcome recorded"),
            "G7": dict(what="energies of rings with n = 1 to 6 and of compact lumps of the same degree", accept="no prediction; if any lump of degree n lies below the ring, the ring is called metastable")},
        prospective={
            "P1": dict(statement="If the phase of the confined wave is electromagnetic with integer charge, a stable spin-0 particle of unit charge is pair produced with these cross sections (fb, K = 1.2 for hadrons), and nothing can be tuned but its mass",
                       fb=pick, error="hadrons 15%; form factor of the quantum at most s/(4 pi f)^2, f^2 = 2 F^2", angular="sin^2 theta", threshold="beta^3"),
            "P2": dict(statement="no ring pair below 2 n x 3.5 m; every ring of n turns and mass M comes with a stable charged scalar of mass m <= M/(3.5 n)", falsified_by="a neutral family with the ring's level pattern and winding n >= 4 at mass M, together with an exclusion of stable unit-charge scalars up to M/(3.5 n)"),
            "P3": dict(statement="5 E(3+)^2 = 66 E(2-)^2 - 60 E(2+)^2 and 5 E(3-)^2 = 48 E(2-)^2 - 40 E(2+)^2, up to C/n^2; no coupling enters", rules={k: [str(c) for c in v] for k, v in rules.items()}),
            "P4": dict(statement="total ring number is conserved: rings appear only as n with -n, with one photon only in C-odd combinations (0++ with 1+-, 1+- with 2++)")},
        statistics=dict(
            existence="counting experiment for stable charged particles: Poisson with the experiment's own background estimate b and its error folded in; claim at one-sided p < 2.9e-7 after multiplying by the number of independent mass windows (12 between 0.5 and 4 TeV)",
            exclusion="CLs < 0.05 against P1 with 15% (hadrons) or 5% (leptons) signal error",
            identity="a claimed charged scalar counts for this model only if spin 0 (sin^2 theta or beta^3) is preferred over spin 1/2 at 3 sigma and the rate agrees with P1 within errors",
            rings="chi^2 of the two relations P3 with covariances of the four measured energies plus the finite-size terms of the coupled solver; no level may be reassigned after looking",
            forbidden="no use of the historical 7.0258 feature or of any spectrum already opened; no new observed dataset is opened in this study"))
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    r = main(*sys.argv[1:3])
    print(json.dumps(r["numerical"]["G1"], indent=1), json.dumps(r["prospective"]["P1"]["fb"]))
