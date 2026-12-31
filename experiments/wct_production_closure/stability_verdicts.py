"""Scores the stability runs against G5 to G7 of Protocol G. python stability_verdicts.py folder charged_scan/file_with_linear_levels out.json"""
import json
import sys
from pathlib import Path

import numpy as np


def main(folder, linear, out):
    d = {f.stem: json.loads(f.read_text()) for f in sorted(Path(folder).glob("*.json"))}
    lin = {w["level"]: w["omega2"] ** .5 for w in json.load(open(linear))["rows"]}
    r = dict(G5={}, G6a={}, G6b={}, G6c={}, G7={})
    for n, x in ((6, 0), (10, 0), (6, 1), (10, 1)):
        for s in "eo":
            t = d.get(f"tail_n{n}_x{x}_{s}")
            c = dict(rows=sorted((w for k, v in d.items() if k.startswith(f"count_n{n}_x{x}_{s}") for w in v["rows"]), key=lambda w: w["p"]))
            if t and c["rows"]:
                ps = [w["p"] for w in c["rows"]]
                full = ps == list(range(ps[-1] + 1))
                r["G5"][f"n={n} x={x} {'even' if s == 'e' else 'odd'}"] = dict(p0=t["p0"], checked_to=ps[-1], every_sector=full, negative=sum(w["negative"] for w in c["rows"]), passed=bool(t["p0"] and ps[-1] >= t["p0"] and full and not any(w["negative"] for w in c["rows"])))
    for k, lev in (("mode_in", "2+"), ("mode_out", "2-")):
        if k in d:
            r["G6a"][k] = dict(omega=d[k]["omega"], linear=lin[lev], ratio=d[k]["omega"] / lin[lev], misfit=d[k]["misfit"], energy=d[k]["energy_change_max"], passed=bool(abs(d[k]["omega"] / lin[lev] - 1) < .08))
    for k in ("kick01", "kick03", "kick10", "mode_in_big"):
        if k not in d:
            continue
        v = d[k]
        e = [m["K"] + m["V"] for m in v["log"]]
        rad = [m["radius"] for m in v["log"]]
        row = dict(energy_change_max=v["energy_change_max"], degree=v["degree"], degree_change=float(max(abs(m["degree"] - v["log"][0]["degree"]) for m in v["log"])), gap=v["gap"], reached=v["log"][-1]["t"], added=(e[0] - v["rest"]) / v["rest"], radius=[min(rad), max(rad)], peak=min(m["peak"] for m in v["log"]))
        if k in ("kick01", "kick03"):
            row["passed"] = bool(v["gap"] == 0 and row["degree_change"] < .1 and v["energy_change_max"] < 1e-4 and row["reached"] > 299)
            r["G6b"][k] = row
        else:
            r["G6c"][k] = row
    for k, v in d.items():
        if v.get("case") in ("lump", "ring"):
            r["G7"][k] = dict(n=v["n"], s=v["s"], m2=v["m2"], h=v["h"], E=v["E"], per_turn=v["per_turn"], degree=v["degree"], moments=v.get("moments"))
    r["axial"] = {str(v["n"]): v["E"] for k, v in d.items() if k.startswith("ring") and "case" not in v}
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:4]), indent=1))
