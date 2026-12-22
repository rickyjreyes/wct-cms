"""Optional CERN range replay. Verifies each byte interval, not full file checksums."""

import json
import awkward as ak
import subprocess
import tempfile
from pathlib import Path

import uproot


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


from concurrent.futures import ThreadPoolExecutor


def fetch(record):
    path = Path("/tmp") / f"{record}.json"
    if not path.exists():
        subprocess.run(
            [
                "curl",
                "-fsSL",
                f"https://opendata.cern.ch/api/records/{record}",
                "-o",
                str(path),
            ],
            check=True,
        )
    d = json.loads(path.read_text())["metadata"]
    f = d["_file_indices"][0]["files"][0]
    url = "https://opendata.cern.ch" + f["uri"].split("eospublic.cern.ch/")[1]
    print(record, d["title"], f["filename"], flush=True)
    reader = RangeReader(url, f["size"])
    with uproot.open(reader) as root:
        t = root["Events"]
        fields = (
            ["genWeight"]
            + [
                "Muon_" + x
                for x in [
                    "pt",
                    "eta",
                    "phi",
                    "mass",
                    "charge",
                    "tightId",
                    "genPartFlav",
                    "genPartIdx",
                ]
            ]
            + ["GenPart_" + x for x in ["pt", "eta", "phi", "mass"]]
        )
        fields += [
            k
            for k in t.keys()
            if k.startswith("HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL") or k == "HLT_DoubleMu0"
        ]
        stop = min(t.num_entries, 50000)
        spans = []
        for k in fields:
            br = t[k]
            for j in range(br.num_baskets):
                if br.basket_entry_start_stop(j)[0] >= stop:
                    break
                offset = br.member("fBasketSeek")[j]
                spans.append((int(offset), int(br.member("fBasketBytes")[j])))

        def pre(span):
            r = RangeReader(url, f["size"])
            r.seek(span[0])
            r.read(span[1])
            reader.cache.update(r.cache)

        print(record, len(spans), flush=True)
        merged = []
        for start, size in sorted(spans):
            if (
                merged
                and start - merged[-1][1] < 200000
                and start - merged[-1][0] < 1500000
            ):
                merged[-1][1] = start + size
            else:
                merged.append([start, start + size])
        with ThreadPoolExecutor(5) as pool:
            list(pool.map(pre, [(i, j - i) for i, j in merged]))
        a = t.arrays(fields, entry_stop=stop)
        ak.to_parquet(a, f"/tmp/mc{record}.ak")
        print(record, len(a), a.fields, flush=True)


if __name__ == "__main__":
    import sys

    fetch(int(sys.argv[1]))
