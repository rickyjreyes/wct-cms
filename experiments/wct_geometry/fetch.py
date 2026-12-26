"""Extract the files chosen by Protocol B and reduce them to histograms.  python fetch.py WORK_FOLDER OUT_FOLDER   (needs network, about 5 min)

pairpt/  2D histograms of all entries (templates.py)     mass/  mass histograms of all entries (histos.py)
first/   mass histograms of the first 100,000 entries, the sampling of the historical runs
"""
from __future__ import annotations

import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from spectra import ROOT

HERE = Path(__file__).parent
AUDIT = ROOT / "audit/2026-12-26-geometry"


def main(work, out):
    work, out = Path(work), Path(out)
    uri = {}
    for r in (30555, 30522):
        meta = json.loads((ROOT / f"audit/2026-09-06/baseline/cms{r}.json").read_text())
        for i in meta.get("metadata", meta)["_file_indices"]:
            uri |= {f["filename"]: f for f in i["files"]}
    jobs = [(f"{p}{i:02d}", f) for p, v in json.loads((AUDIT / "protocol_b_files.json").read_text()).items() for i, f in enumerate(v)]
    for d in ("pairpt", "mass", "first"):
        (out / d).mkdir(parents=True, exist_ok=True)

    def run(job):
        label, name = job
        url = "https://opendata.cern.ch" + uri[name]["uri"].split("eospublic.cern.ch/")[1]
        call = lambda *a: subprocess.run([sys.executable, *map(str, a)], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
        for kind, stop in (("full", 10**9), ("first", 100000)):
            f = work / f"{label}_{kind}.npz"
            for t in range(3):
                if f.exists():
                    break
                try:
                    call("extract.py", url, f, "--stop", stop)
                except subprocess.CalledProcessError:
                    if t == 2:
                        raise
        call("templates.py", "cache", out / f"pairpt/{label}.npz", work / f"{label}_full.npz")
        call("histos.py", out / f"mass/{label}.npz", work / f"{label}_full.npz")
        call("histos.py", out / f"first/{label}.npz", work / f"{label}_first.npz")
        print(label, name, uri[name]["size"], uri[name]["checksum"], flush=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(run, jobs))


if __name__ == "__main__":
    main(*sys.argv[1:3])
