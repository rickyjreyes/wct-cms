"""Generator-level dimuon mass histograms from the public CMS Drell-Yan simulation (descriptive input of unfolded.py and posthoc.py).

python generator.py hard URL OUT.npz STOP         hard-process mass only             -> summed into histograms/lhe.npz
python generator.py radiation URL OUT.npz STOP    hard process and final muons       -> summed into histograms/radiation.npz
Files used: histograms/mc_dy10.json, mc_dy50.json (indices in the report).
"""
import sys

import awkward as ak
import numpy as np
import uproot


def mass(e, pre, use):
    p, y, f = (ak.to_numpy(e[f"{pre}_{k}"][use]).astype(float) for k in ("pt", "eta", "phi"))
    return np.sqrt(np.maximum(2 * p[:, 0] * p[:, 1] * (np.cosh(y[:, 0] - y[:, 1]) - np.cos(f[:, 0] - f[:, 1])), 0))


def main(kind, url, out, stop):
    t = uproot.open(url, client_kwargs={"trust_env": True})["Events"]
    lhe = [f"LHEPart_{k}" for k in ("pt", "eta", "phi", "pdgId")]
    gen = [f"GenPart_{k}" for k in ("pt", "eta", "phi", "pdgId", "status", "statusFlags")]
    E = np.geomspace(10, 200, 1201) if kind == "hard" else np.geomspace(5, 200, 1476)
    H, B, N = np.zeros(len(E) - 1), np.zeros(len(E) - 1), 0
    stop = min(int(stop), t.num_entries)
    for lo in range(0, stop, 100000):
        e = t.arrays(lhe + (gen if kind != "hard" else []), entry_start=lo, entry_stop=min(lo + 100000, stop))
        N += len(e)
        a = abs(e.LHEPart_pdgId) == 13
        ok = ak.sum(a, axis=1) == 2
        if kind != "hard":
            g = (abs(e.GenPart_pdgId) == 13) & (e.GenPart_status == 1) & ((e.GenPart_statusFlags >> 8) & 1 == 1)
            ok = ok & (ak.sum(g, axis=1) == 2)
            B += np.histogram(mass(e[ok], "GenPart", g[ok]), E)[0]
        H += np.histogram(mass(e[ok], "LHEPart", a[ok]), E)[0]
    np.savez_compressed(out, edges=E, hard=H, final=B, N=N)


if __name__ == "__main__":
    main(*sys.argv[1:])
