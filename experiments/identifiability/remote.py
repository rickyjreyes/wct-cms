"""Optional CERN range replay. Verifies each byte interval, not full file checksums."""

import json
import os
import awkward as ak
import subprocess
import tempfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import uproot
from cms_wct.cmsio import extract_dimuon_masses, load_golden_json


class RangeReader:
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
        self.cache = {}
        self.local = Path("data/audit_inputs") / url.split("/")[-1]

    def seek(self, pos, whence=0):
        self.pos = [0, self.pos, self.size][whence] + pos
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        start = self.pos
        end = self.size if n < 0 else min(start + n, self.size)
        self.pos = end
        if end <= start:
            return b""
        if self.local.exists() and end <= self.local.stat().st_size:
            with self.local.open("rb") as f:
                f.seek(start)
                return f.read(end - start)
        for i, data in self.cache.items():
            if i <= start and end <= i + len(data):
                return data[start - i : end - i]
        stop = min(self.size, max(end, start + 262144))
        span = f"{start}-{stop - 1}"
        with tempfile.NamedTemporaryFile() as h:
            data = subprocess.check_output(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--max-time",
                    "90",
                    "-D",
                    h.name,
                    "-r",
                    span,
                    self.url,
                ]
            )
            if (
                len(data) != stop - start
                or f"content-range: bytes {span}/{self.size}"
                not in h.read().decode().lower()
            ):
                raise IOError(span)
        self.cache[start] = data
        return data[: end - start]

    def close(self):
        pass


def replay(job):
    label, url, size = job
    args = SimpleNamespace(
        tree="Events",
        step_size=100000,
        max_events=100000,
        tight_id=True,
        medium_id=False,
        muon_pt_min=4.0,
        muon_eta_max=2.4,
    )
    cert = load_golden_json(str(next(Path("data/cert/14221").glob("*.txt"))))
    cache = Path("/tmp/cms_" + label + ".ak")
    if os.getenv("CMS_REUSE") == "1":
        arrays = ak.from_parquet(cache)
        raw = {k: arrays[k] for k in arrays.fields}
    else:

        def capture(sources, **kw):
            with uproot.open(RangeReader(url, size)) as f:
                raw = f["Events"].arrays(kw["expressions"], entry_stop=100000, how=dict)
                ak.to_parquet(ak.zip(raw, depth_limit=1), cache)
                yield raw

    def reuse(sources, **kw):
        yield raw

    with patch.object(
        uproot, "iterate", reuse if os.getenv("CMS_REUSE") == "1" else capture
    ):
        m, counters = extract_dimuon_masses([url], args, cert)
    np.save("/tmp/cms_" + label + os.environ.get("CMS_SUFFIX", "") + ".npy", m)
    print(label, counters, flush=True)


if __name__ == "__main__":
    jobs = []
    for label, prefix, record in zip(
        ("H1", "H2", "G1", "G2"),
        ("127C", "183B", "05DD", "209D"),
        (30555, 30555, 30522, 30522),
    ):
        meta = json.loads(
            Path(f"audit/2026-09-06/baseline/cms{record}.json").read_text()
        )
        item = next(
            v
            for v in meta["metadata"]["_file_indices"][0]["files"]
            if v["filename"].startswith(prefix)
        )
        jobs.append(
            (
                label,
                "https://opendata.cern.ch" + item["uri"].split("eospublic.cern.ch/")[1],
                item["size"],
            )
        )
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(replay, jobs))
