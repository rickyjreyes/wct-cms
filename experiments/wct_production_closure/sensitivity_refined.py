"""The reach table once more with the rate normalised to the official slepton cross-sections (production_checks.table) in place of the frozen K = 1.2 +- 15%.
Statistics, windows and acceptances as frozen. The frozen table in sensitivity.json is not touched."""
import json
import sys
from pathlib import Path

import numpy as np

import sensitivity as s
from rates import MACHINES, PDF, pp

A = Path(__file__).resolve().parents[2] / "audit/2026-12-31-production/production"


def main(out, pdf):
    P = PDF(pdf)
    ratio = [v["ratio"][0] for v in json.loads((A / "independent.json").read_text())["slepton_table"]]
    s.K["pp"] = float(np.mean(ratio))                                 # 0.97 to 1.04 between 100 and 600 GeV with this density set
    err = .10                                                         # extrapolation to other masses and energies, density set
    ex, claim = s.events_for_exclusion(.5, .25, err), s.events_for_claim(.5, .25)[1]
    r = dict(K=s.K["pp"], error=err, exclusion=ex, claim=claim, acceptance={}, reach=[])
    for m in (510., 520.):
        n = s.K["pp"] * 1e3 * pp(P, 13000., m, n=70) * 101
        r["acceptance"][str(int(m))] = dict(pairs=n, acceptance=ex / n)
    for name, kind, rs, L in MACHINES:
        if kind == "pp":
            r["reach"].append(dict(machine=name, **{str(e): dict(excluded=s.reach(kind, rs, L, ex, e, P), found=s.reach(kind, rs, L, claim, e, P)) for e in (.15, .3, .6)}))
    json.dump(r, open(out, "w"), indent=1)
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=1))
