"""Registry of predictions, frozen with Protocol F. Numbers are computed here, not typed."""
import json
import sys
from math import sqrt

from photon_transitions import band, width_ratio

PROSPECTIVE = "LHC Run 3 (2022-2026, 13.6 TeV): pair-mass spectra of soft same-flavour lepton pairs with missing momentum, CMS and ATLAS, first public release after this freeze"
PHOTON = "e+ e- collider at fixed energy above twice the ring mass, soft photons with missing energy (future machine; see experiments.json)"
SEMI = ["ring at rest of a Lorentz-invariant theory with positive energy", "thin ring, at least 10 turns", "vibrations small compared with the radius"]


def rows():
    r = []

    def add(id, rank, status, observable, value, error, derivation, assumptions, free, data, accept, falsify, background, cls="independent of all data examined in this repository"):
        r.append(dict(id=id, rank=rank, status=status, observable=observable, central_value=value, uncertainty=error, derivation=derivation, assumptions=assumptions, free_parameters=free,
                      target_dataset=data, acceptance=accept, falsification=falsify, expected_background=background, independence=cls))
    five = "only when the levels are each established above 5 sigma global: |ln(measured/predicted)| more than 5 total standard deviations"
    ok = "within 2 total standard deviations, with a relation probability (photon_boxes.relation) below 2.9e-7 for a 5 sigma claim"
    bg = "drawn from control regions of the experiment; reference shape in ring_statistics.background"
    add("F-1", 1, "CONDITIONALLY_TESTABLE", "E(2-)/E(2+), lowest level of each parity", sqrt(5 / 3), .005, "reports/01 section 4", SEMI, [], [PROSPECTIVE, PHOTON], ok, five, bg)
    add("F-2", 2, "CONDITIONALLY_TESTABLE", "E(3-)/E(2+)", 2 * sqrt(2), .015 * 2 * sqrt(2), "reports/01 section 4", SEMI, [], [PROSPECTIVE, PHOTON], ok, five, bg)
    add("F-3", 3, "CONDITIONALLY_TESTABLE", "E(3+)/E(2+)", sqrt(10), .015 * sqrt(10), "reports/01 section 4", SEMI, [], [PROSPECTIVE, PHOTON], ok, five, bg)
    add("F-4", 4, "CONDITIONALLY_TESTABLE", "lepton-pair mass spectrum of each level, y = 1 - m^2/E^2",
        {"2-": "y^(5/2)", "3+": "y^(7/2)", "2+": "(7/39) y^(3/2) [(4y-3)^2 + 6(1-y)] + (32/39) y^(7/2)"}, "relative corrections (E R)^2", "reports/02 section 4", SEMI + ["E R much less than 1"], ["end point E", "yield"],
        [PROSPECTIVE], "goodness of fit above 5% with one end point", "shape rejected at 5 sigma after an established signal", bg)
    add("F-5", 5, "CONDITIONALLY_TESTABLE", "logarithmic width of the photon box of every level", "equal for all levels", "of order E/M", "reports/05 section 3", SEMI + ["pair production of one ground state and one excited state at fixed energy"],
        ["one common rapidity"], [PHOTON], "equal within 2 sd", "unequal at 5 sd", "flat in ln E, reference only")
    add("F-6", 6, "CONDITIONALLY_TESTABLE", "photon width ratio (2+)/(2-)", f"{width_ratio()} E(2+)^2/(M b), b = rotational constant", "10% (finite ring)", "reports/02 section 3", SEMI, ["M, b and E(2+) from independent mass measurements"], [PHOTON], "within 2 sd", "5 sd", "not applicable")
    add("F-7", 7, "CONDITIONALLY_TESTABLE", "shares of the 2- photon line among rotational states J of the ground band, before phase space",
        {f"C={c:+d}": {str(k): str(v) for k, v in band(2, 2, c).items()} for c in (-1, 1)}, "none at leading order", "reports/02 section 5", SEMI + ["rotational splitting resolved"], [], [PHOTON], "within 2 sd", "5 sd", "not applicable")
    add("F-8", 8, "CONDITIONALLY_TESTABLE", "ground band", "M + b J(J+1), J^PC = 0++, 1+-, 2++, 3+-, ...", "corrections J^2/n^2", "reports/01 section 4", SEMI, ["M", "b"], [PHOTON], "spacing ratios 1:2:3 within 2 sd", "5 sd", "not applicable")
    add("F-9", 9, "CONDITIONALLY_TESTABLE", "E(2-)^2 / (12 b n^2 (M[n+1] + M[n-1] - 2 M[n]))", 1., "1/n", "reports/01 section 4", SEMI + ["three neighbouring winding numbers observed"], ["n"], [PHOTON], "within 2 sd", "5 sd", "not applicable")
    add("F-10", 10, "MATHEMATICALLY_DERIVED_ONLY", "M b / (n E(2+))^2", [.33, .83], "range over ten coupling choices", "reports/04 section 3", SEMI + ["the action of tied_string.py"], ["two couplings"], [], "not a test", "not a test", "not applicable")
    add("F-11", 11, "CONDITIONALLY_TESTABLE", "levels of a ring turning with a nearly light-like current, in units of the rotational spacing", "out-of-plane p x 2 (1 - J W/M), J W/M = 0.50 +- 0.01: evenly spaced; M^2 proportional to J", .02, "reports/01 section 5", ["charged ring of the carrier-string action, large J"],
        ["one spacing"], [PHOTON], "within 2 sd", "5 sd", "not applicable")
    add("F-12", 12, "MATHEMATICALLY_DERIVED_ONLY", "E(l=3)/E(l=2) of a relativistic droplet", sqrt(30 / 8), "1.80 to 1.90 for radii 5 to 41 in units of the inverse quantum mass", "reports/03 section 3", ["droplet large compared with its surface"], ["size"], [], "not a test", "not a test", "not applicable")
    add("F-13", 13, "TEST F1", "kappa in E^2 = M^2 + kappa p^2 for J/psi, Y(1S) and Z, if these were three states of the bare action", "at most one can equal 1; the computed states span 0.01 to 0.49 in one unit", "states agree with each other to 1% only on a tuned surface",
        "reports/01 section 3", ["bare preferred-frame action", "one speed of light"], ["speed of light"], ["CMS 2016 dimuon files opened under Protocol C (not blind, not reserved)"],
        "none: the outcome expected from known Lorentz invariance is a rejection", "|kappa - 1| below 0.01 at 5 sigma for all three", "smooth, fitted", "known physics fixes the expected outcome; no discovery value")
    add("F-H", None, "FALSIFIED", "historical map sqrt(6) -> k = 7.0258", "see Protocols C and E", "", "docs/CMS_GEOMETRY_REPORT_C_2026-12-26.md", [], [], [], "", "all four frozen criteria failed; verdict stands", "", "found after the historical data were examined")
    return r


if __name__ == "__main__":
    json.dump(dict(frozen="2026-12-31", predictions=rows()), open(sys.argv[1], "w"), indent=1)
