"""Scores the stability runs. python stability_verdicts.py folder charged_scan/file_with_linear_levels out.json

G5 to G7 as frozen in Protocol G; "refined" holds the scores of Amendment 4 and the runs that check box, mesh and wall. The two are never merged.
"""
import json
import sys
from pathlib import Path

import numpy as np


def drift(v):
    """Evolution run in numbers: conserved quantities, cut, lattice degree, integer ring number."""
    log = v["log"]
    e = [m["K"] + m["V"] for m in log]
    turns = sorted({int(q) for m in log if m.get("turns") is not None for q in np.ravel(m["turns"])})         # two counts per sample, both must agree
    return dict(h=v["h"], reached=log[-1]["t"], added=(e[0] - v["rest"]) / v["rest"], energy_change_max=v["energy_change_max"], degree_change=float(max(abs(m["degree"] - log[0]["degree"]) for m in log)), turns=turns, gap=v["gap"],
                gauss=max(m["gauss"] for m in log), radius=[min(m["radius"] for m in log), max(m["radius"] for m in log)])


def sectors(d):
    """Counts of negative directions in every sector, runs at other couplings."""
    r = {}
    for k, v in d.items():
        if k.startswith("full_"):
            p = [w["p"] for w in v["rows"]]
            r[k] = dict(n=v["n"], s=v["s"], m2=v["m2"], h=v["h"], B=v["B"], p0=v["p0"], every_sector=bool(v["p0"] and p == list(range(p[-1] + 1)) and p[-1] >= v["p0"]), negative={str(w["p"]): w["negative"] for w in v["rows"] if w["negative"]})
    return r


def refined(d, lin2):
    """Amendment 4: integer ring number at every sample, no cut, energy to 1e-4, and the lattice degree drifting less on the finer mesh by (h/h')^2 = 0.64 +- 0.25."""
    r = dict(G6b={}, G6a={}, box={}, G7={})
    for k in ("kick01", "kick03"):
        if k + "_h.2" in d:
            w, old = drift(d[k + "_h.2"]), drift(d[k])
            w["degree_ratio"] = w["degree_change"] / old["degree_change"]
            c = dict(turns=w["turns"] == [-6], gap=w["gap"] == 0, energy=w["energy_change_max"] < 1e-4, ratio=abs(w["degree_ratio"] - .64) < .25, time=w["reached"] > 299)
            r["G6b"][k] = dict(w, conditions=c, passed=bool(all(c.values())))
    for k, lev in (("mode_in", "2+"), ("mode_out", "2-")):
        if k + "_h.2" in d:
            w = d[k + "_h.2"]
            r["G6a"][k] = dict(drift(w), omega=w["omega"], linear=lin2[lev], ratio=w["omega"] / lin2[lev], misfit=w["misfit"], passed=bool(abs(w["omega"] / lin2[lev] - 1) < .08))
    if "mode_in_box" in d:
        r["box"]["vibration"] = dict(drift(d["mode_in_box"]), omega=d["mode_in_box"]["omega"], small_box=d["mode_in"]["omega"], change=d["mode_in_box"]["omega"] / d["mode_in"]["omega"] - 1)
    if "mode_in_big_sponge" in d:
        r["box"]["absorbing wall, displaced by 30%"] = dict(drift(d["mode_in_big_sponge"]), omega=d["mode_in_big_sponge"]["omega"], hard_wall=d["mode_in_big"]["omega"])
    for n in range(1, 7):                                             # lightest state from a compact start against the ring, same mesh
        rows = []
        for k, v in d.items():
            if v.get("case") == "lump" and v["n"] == n and (v["s"], v["m2"]) == (1., .1):
                q = [w for w in d.values() if w.get("case") == "ring" and (w["n"], w["s"], w["m2"], w["h"]) == (n, 1., .1, v["h"])]
                still = v.get("settled")
                rows.append(dict(run=k, h=v["h"], lump=v["E"], kinetic=v["kinetic"], turns=v.get("turns"), at_rest=bool(v["kinetic"] < 1e-3 * v["E"] / 100 and (still is None or len(still) < 2 or still[-2] - still[-1] < 1e-5 * still[-1])),
                                 moments=sorted(v["moments"]), ring=q[0]["E"] if q else None, difference=v["E"] / q[0]["E"] - 1 if q else None))
        ring = sorted((w["h"], w["E"]) for w in d.values() if w.get("case") == "ring" and w["n"] == n and (w["s"], w["m2"]) == (1., .1))
        fit = np.polyfit([h * h for h, _ in ring[:2]], [e for _, e in ring[:2]], 1) if len(ring) > 1 else None
        r["G7"][str(n)] = dict(compact=sorted(rows, key=lambda w: (w["h"], w["run"])), ring={str(h): e for h, e in ring}, ring_limit=float(fit[1]) if fit is not None else None)
    return r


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
    r["sectors_at_other_couplings"] = sectors(d)
    f = Path(linear).parent / "s1_m.1_n6_x0_h.2_far6.json"
    r["refined"] = refined(d, {w["level"]: w["omega2"] ** .5 for w in json.load(open(f))["rows"]}) if f.exists() else {}
    Path(out).write_text(json.dumps(r, indent=1) + "\n")
    return r


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:4]), indent=1))
