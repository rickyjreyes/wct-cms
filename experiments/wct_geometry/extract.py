"""Read only the muon branches needed here from public CMS NanoAOD over HTTPS and store certified muons compactly.

python extract.py URL OUT.npz [--start 0 --stop 100000] [--mc]
Entries are capped before certification, as in the historical analysis.  Nothing is histogrammed or scored here.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

ROOT = Path(__file__).resolve().parents[2]
CERT = ROOT / "data/cert/14221/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON_MuonPhys.txt"
TRIGGERS = ["HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL", "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ", "HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL",
            "HLT_Mu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ", "HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL", "HLT_TkMu17_TrkIsoVVL_TkMu8_TrkIsoVVL_DZ",
            "HLT_Mu17_Mu8", "HLT_Mu17_Mu8_DZ", "HLT_Mu17_Mu8_SameSign", "HLT_Mu17_Mu8_SameSign_DZ", "HLT_Mu17_TkMu8_DZ",
            "HLT_Mu20_Mu10", "HLT_Mu20_Mu10_DZ", "HLT_Mu20_Mu10_SameSign", "HLT_Mu20_Mu10_SameSign_DZ",
            "HLT_Mu27_TkMu8", "HLT_Mu30_TkMu11", "HLT_Mu40_TkMu11", "HLT_TripleMu_5_3_3", "HLT_TripleMu_12_10_5", "HLT_TripleMu_5_3_3_DZ_Mass3p8",
            "HLT_Mu8", "HLT_Mu17", "HLT_Mu20", "HLT_Mu8_TrkIsoVVL", "HLT_Mu17_TrkIsoVVL", "HLT_TkMu17", "HLT_TkMu20",
            "HLT_DoubleMu8_Mass8_PFHT250", "HLT_DoubleMu8_Mass8_PFHT300", "HLT_DiMu9_Ele9_CaloIdL_TrackIdL",
            "HLT_DoubleMu18NoFiltersNoVtx", "HLT_L2DoubleMu23_NoVertex", "HLT_TrkMu15_DoubleTrkMu5NoFiltersNoVtx", "HLT_TrkMu17_DoubleTrkMu8NoFiltersNoVtx",
            "HLT_DoubleMu33NoFiltersNoVtx", "HLT_DoubleMu38NoFiltersNoVtx", "HLT_DoubleMu23NoFiltersNoVtxDisplaced", "HLT_DoubleMu28NoFiltersNoVtxDisplaced"]
MUON = ["Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge", "Muon_tightId", "Muon_pfRelIso04_all"]


def certified(run, lumi):
    table = {int(k): np.asarray(v) for k, v in json.loads(CERT.read_text()).items()}
    ok = np.zeros(len(run), bool)
    for r in np.unique(run):
        if int(r) in table:
            i = np.flatnonzero(run == r)
            a = table[int(r)]
            ok[i] = ((lumi[i, None] >= a[:, 0]) & (lumi[i, None] <= a[:, 1])).any(1)
    return ok


def main():
    p = argparse.ArgumentParser()
    p.add_argument("url"); p.add_argument("out", type=Path)
    p.add_argument("--start", type=int, default=0); p.add_argument("--stop", type=int, default=100000); p.add_argument("--mc", action="store_true")
    a = p.parse_args()
    t0 = time.time()
    kw = {"client_kwargs": {"trust_env": True}} if a.url.startswith("http") else {}
    tree = uproot.open(a.url, **kw)["Events"]
    total = tree.num_entries
    have = [t for t in TRIGGERS if t in tree.keys()]
    parts = []
    for lo in range(a.start, min(a.stop, total), 200000):
        hi = min(lo + 200000, a.stop, total)
        ev = tree.arrays(MUON + ["run", "luminosityBlock", "event"] + have, entry_start=lo, entry_stop=hi)
        run, lumi = ev["run"].to_numpy(), ev["luminosityBlock"].to_numpy()
        ok = np.ones(len(run), bool) if a.mc else certified(run, lumi)
        ncert = int(ok.sum())
        good = (ev.Muon_pt >= 4) & (abs(ev.Muon_eta) <= 2.4) & ev.Muon_tightId
        ok &= ak.sum(good, axis=1).to_numpy() >= 2
        ev, good = ev[ok], good[ok]
        rec = {k: ak.flatten(ev[k][good]).to_numpy() for k in MUON if k != "Muon_tightId"}
        rec["n"] = ak.sum(good, axis=1).to_numpy().astype(np.int16)
        rec["run"], rec["event"] = run[ok], ev["event"].to_numpy()
        rec["trigger"] = sum((np.asarray(ev[t], dtype=np.uint64) << np.uint64(i)) for i, t in enumerate(TRIGGERS) if t in have)
        parts.append((rec, ncert))
        print(a.out.name, hi, round(time.time() - t0, 1), "s", flush=True)
    out = {k: np.concatenate([r[k] for r, _ in parts]) for k in parts[0][0]}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out, **out, meta=json.dumps(dict(url=a.url, start=a.start, stop=min(a.stop, total), entries_in_file=total, certified=sum(c for _, c in parts), triggers=TRIGGERS, missing=[t for t in TRIGGERS if t not in have], mc=a.mc)))


if __name__ == "__main__":
    main()
