"""Erratum to the charge-density variant of Protocol A (reported, never decisive).

quarkonium.py used <1/r>^2.  The protocol says <kappa^2> with kappa = 1/r, that is <1/r^2>; this script computes it.
The frozen files stay as they were evaluated.  Also checks the primary current-weighted average against a direct 2D integral."""
import json

import numpy as np

from geometry import frequency
from quarkonium import PDG, POTENTIALS, radial
from spectra import ROOT


def main(h=0.002):
    out = {}
    for name, (V, mc, mb) in POTENTIALS.items():
        E0, check = {}, {}
        for state, mass, i in (("J/psi", mc, 0), ("psi(2S)", mc, 1), ("Upsilon(1S)", mb, 0), ("Upsilon(2S)", mb, 1), ("Upsilon(3S)", mb, 2)):
            r, _, u = radial(V, mass, i + 1, h)
            u = u[:, i]
            E0[state] = float(np.sqrt(2 / 3 * np.sum(u**2 / r**2) * h))
            rho = (u / r) ** 2
            j = np.abs(np.gradient(rho, h))
            th = (np.arange(4000) + 0.5) * np.pi / 4000
            num, den = np.sum(j) * np.sum(np.ones_like(th)), np.sum(j * r * r) * np.sum(np.sin(th) ** 2)
            check[state] = float(np.sqrt(2 / 3 * num / den))
        out[name] = dict(E0_density=E0, k_primary=float(frequency(E0["J/psi"] ** 2, E0["Upsilon(1S)"] ** 2)), E0_current_direct=check)
    out["pdg"] = PDG
    return out


if __name__ == "__main__":
    r = main()
    (ROOT / "audit/2026-12-26-geometry/geometry/density_erratum.json").write_text(json.dumps(r, indent=1) + "\n")
    print(json.dumps(r, indent=1))
