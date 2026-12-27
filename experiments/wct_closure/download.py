"""Extract the simulated muons used by simulated.py.  python download.py FOLDER     (276 + 2 remote reads, about 20 min, resumable)
QCD goes to FOLDER/qcd, Drell-Yan to FOLDER/dy. The data files are those of Protocol C: ../wct_geometry/protocol_c.py fetch."""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIST = HERE.parents[1] / "audit/2026-12-26-closure/simulation/files.json"


def main(folder):
    d, jobs = json.loads(LIST.read_text()), []
    for kind in ("qcd", "dy"):
        out = Path(folder).resolve() / kind
        out.mkdir(parents=True, exist_ok=True)
        jobs += [(out / f["out"], f) for f in d[kind]]

    def run(j):
        out, f = j
        for _ in range(3):
            if out.exists():
                return
            url = "https://opendata.cern.ch" + f["uri"].split("eospublic.cern.ch/")[1]
            subprocess.run([sys.executable, str(HERE.parent / "wct_geometry/extract.py"), url, str(out), "--mc", "--stop", str(f["events"])], stdout=subprocess.DEVNULL)
        raise RuntimeError(f"failed: {f['uri']}")

    with ThreadPoolExecutor(6) as ex:
        list(ex.map(run, jobs))


if __name__ == "__main__":
    main(sys.argv[1])
