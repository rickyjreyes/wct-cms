"""Protocol C, stage 2: single evaluation on unopened CMS files and on the unopened dielectron cross section.

python protocol_c.py choose                                    frozen file list
python protocol_c.py fetch WORK_FOLDER                         extract and reduce the files (network)
python protocol_c.py rehearse WORK_FOLDER OUT.json             opened files only: H* + G* of Protocol B split in two halves
python protocol_c.py evaluate WORK_FOLDER PAPER.txt OUT.json   the single evaluation
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import constrained
import crosssection
from collective import VARIANTS, fitted, inject, mixed, per_file, pipeline, summary, total
from constrained import X, Fit, load, wave
from general import families
from plane import STEP
from plane_fit import LNM, cell_wave
from prospective import OPENED
from spectra import ROOT
from study import templates

HERE = Path(__file__).parent
AUDIT = ROOT / "audit/2026-12-26-geometry"
FILES = AUDIT / "protocol_c_files.json"
HISTORICAL = 0.123
SYSTEMATIC = 0.02  # spread of the locked amplitude over the 15 variants in the 16 opened files is 0.6 to 1.3 %
ISO_SYSTEMATIC = 0.03  # as in Protocol B
PRIOR = 0.2
CONTROLS = np.round(np.arange(3.0, 20.01, 0.1), 3)
WIDTHS_LN = (0.03, 0.10)
GRID = 0.02
COMBS = 400
OLD = ["H1", "H2", "G1", "G2"] + [f"{p}{i:02d}" for p in "HG" for i in range(6)]


# ---------------------------------------------------------------- files
def listing():
    out = {}
    for p, r in (("H", 30555), ("G", 30522)):
        meta = json.loads((ROOT / f"audit/2026-09-06/baseline/cms{r}.json").read_text())
        out[p] = {f["filename"]: f for i in meta.get("metadata", meta)["_file_indices"] for f in i["files"]}
    return out


def choose():
    """The order of Protocol B (SHA-256 of the name), positions 7 to 12 in each period"""
    d = {p: sorted((f for f in v if f.endswith(".root") and not f.startswith(OPENED)), key=lambda f: hashlib.sha256(f.encode()).hexdigest()) for p, v in listing().items()}
    used = json.loads((AUDIT / "protocol_b_files.json").read_text())
    assert all(d[p][:6] == used[p] for p in d)
    return {p: v[6:12] for p, v in d.items()}


def fetch(work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    info = {k: v for d in listing().values() for k, v in d.items()}
    jobs = [(f"{p}{i + 6:02d}", f) for p, v in json.loads(FILES.read_text()).items() for i, f in enumerate(v)]

    def run(job):
        label, name = job
        url = "https://opendata.cern.ch" + info[name]["uri"].split("eospublic.cern.ch/")[1]
        call = lambda *a: subprocess.run([sys.executable, *map(str, a)], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
        f = work / f"{label}_full.npz"
        for t in range(3):
            if f.exists():
                break
            try:
                call("extract.py", url, f, "--stop", 10**9)
            except subprocess.CalledProcessError:
                if t == 2:
                    raise
        call("plane.py", AUDIT / f"validation/plane/{label}.npz", f)
        call("templates.py", "cache", AUDIT / f"validation/pairpt/{label}.npz", f)
        print(label, name, info[name]["size"], info[name]["checksum"], flush=True)

    for d in ("plane", "pairpt"):
        (AUDIT / "validation" / d).mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(run, jobs))


# ---------------------------------------------------------------- isolated pairs, simulated-sample ratio as a nuisance
def isolated(n, hf, degree, waves):
    """Amplitudes averaged over the ratio f of the simulated samples with weight exp(-(chi2 + (ln f/0.2)^2)/2)"""
    keep, rows = constrained.XSEC["dy10"], []
    try:
        for f in np.exp(np.linspace(-0.3, 0.3, 13)):
            constrained.XSEC["dy10"] = keep * f
            F = Fit(n, templates()[1], hf, degree).run()
            e, s, g = F.linear(waves)
            rows.append((np.log(f), F.chi2 + (np.log(f) / PRIOR) ** 2, e, s, F.ndf))
    finally:
        constrained.XSEC["dy10"] = keep
    c = np.array([r[1] for r in rows])
    w = np.exp(-(c - c.min()) / 2)
    w /= w.sum()
    e = sum(a * r[2] for a, r in zip(w, rows))
    v = sum(a * (r[3] ** 2 + (r[2] - e) ** 2) for a, r in zip(w, rows))
    i = int(np.argmin(c))
    return dict(degree=degree, chi2=float(rows[i][1]), ndf=rows[i][4], ratio=float(np.exp(sum(a * r[0] for a, r in zip(w, rows)))), amplitude=e.tolist(), error=np.sqrt(v).tolist())


class Isolated:
    """Same interface as Plane.score for the isolated pairs (degree 2, best sample ratio)"""

    def __init__(self, n, hf, ratio):
        keep = constrained.XSEC["dy10"]
        constrained.XSEC["dy10"] = keep * ratio
        try:
            self.f = Fit(n, templates()[1], hf, 2).run()
        finally:
            constrained.XSEC["dy10"] = keep
        self.dispersion = max(self.f.chi2 / self.f.ndf, 1.0)

    def score(self, waves):
        F = self.f
        mu, v = F.parts(F.p)
        b = np.exp(F.p[1]) * F.hf
        J = np.c_[mu, b * mu / (np.exp(F.p[0]) * F.dy[0] + b), mu[:, None] * F.P]
        w = 1 / np.sqrt(mu + v)
        Q = np.linalg.qr(J * w[:, None])[0]
        A = np.array([g[F.use] for g in waves]).T * (mu * w)[:, None]
        raw = (A * A).sum(0)
        A, r = A - Q @ (Q.T @ A), (F.n - mu) * w
        return A.T @ (r - Q @ (Q.T @ r)), A.T @ A, raw


# ---------------------------------------------------------------- predictive tests
def candidates():
    g = json.loads((AUDIT / "geometry/general.json").read_text())
    k = {name: v["first_pair_k"] for name, v in g["collective"].items()}
    k |= {f"orbits, {p}": v["collective"]["equal_eigenvalue"] for p, v in g["orbits"].items()}
    return {a: b for a, b in k.items() if b is not None} | {"circular quarkonium (Protocol A)": 7.919}


def waves_at(k, kind):
    return cell_wave(k, 0.0) if kind == "plane" else wave(k, 0.0)


def predictive(old, new, kind):
    """Amplitude and phase from the opened files, then the chi2 change they give in the new files (background refitted there)"""
    def gain(k):
        g = waves_at(k, kind)
        u, I, _ = old.score(g)
        e = np.linalg.solve(I, u)
        v, K, _ = new.score(g)
        return float(2 * e @ v - e @ K @ e) / new.dispersion, float(np.hypot(*e)), float(np.hypot(*np.linalg.solve(K, v)))
    con = np.array([gain(k)[0] for k in CONTROLS])
    out = {}
    for name, k in candidates().items():
        a, size, seen = gain(k)
        out[name] = dict(k=k, gain=a, trained_size=size, size_in_new_files=seen, share_of_controls_at_least_as_good=float(np.mean(con >= a)))
    g = cell_wave() if kind == "plane" else wave()
    v, K, _ = new.score(g)
    e = np.array([HISTORICAL, 0.0])
    m = len(out)
    return dict(candidates=out, controls=dict(k=CONTROLS.tolist(), gain=con.tolist()), historical_wave_fixed=float(2 * e @ v - e @ K @ e) / new.dispersion,
                survivors=[n for n, r in out.items() if r["gain"] > 9 and r["share_of_controls_at_least_as_good"] <= 0.05 / m])


def combs(fit, kind):
    """Collective levels as peaks of common relative height at M x (levels), scale M free; compared with random level sets"""
    pos = np.arange(np.log(2.0), np.log(120.0), GRID)
    rng = np.random.default_rng(20261226)
    out = {}
    for s in WIDTHS_LN:
        if kind == "plane":
            t = np.hypot(s, STEP / np.sqrt(24))  # cell width folded in
            L = [s / t * np.exp(-0.5 * ((LNM - x) / t) ** 2) for x in pos]
        else:
            L = [np.exp(-0.5 * ((X - x) / s) ** 2) for x in pos]
        u, I, raw = fit.score(L)
        seen = raw > 0.05 * np.median(raw[raw > 0])

        def best(levels):
            d = np.round(np.log(np.array(levels) / levels[0]) / GRID).astype(int)
            top = (-1.0, 0.0, 0.0)
            for a in range(len(pos)):
                i = a + d[a + d < len(pos)]
                if seen[i].sum() < 2:
                    continue
                q, w = u[i].sum(), I[np.ix_(i, i)].sum()
                if q > 0 and w > 1e-9 and q * q / w / fit.dispersion > top[0]:
                    top = (q * q / w / fit.dispersion, float(np.exp(pos[a])), q / w)
            return top
        ref = np.array([best(np.exp(np.r_[0, np.cumsum(rng.uniform(np.log(1.15), np.log(3.0), 3))]))[0] for _ in range(COMBS)])
        res = {}
        for name, E in families().items():
            g, M, e = best(E)
            res[name] = dict(gain=float(g), lowest_level_GeV=M, height=float(e), share_of_random_sets_at_least_as_good=float(np.mean(ref >= g)))
        out[str(s)] = dict(families=res, random_quantiles=np.quantile(ref, [0.05, 0.5, 0.95]).tolist(), survivors=[n for n, r in res.items() if r["gain"] > 9 and r["share_of_random_sets_at_least_as_good"] <= 0.05 / (len(res) * len(WIDTHS_LN))])
    return out


# ---------------------------------------------------------------- evaluation
def planes(folder, labels):
    return [dict(np.load(Path(folder) / f"{l}.npz")) for l in labels]


def decide(rows, historical=HISTORICAL):
    z = [((historical - e) / s, e / s, e) for e, s in rows]
    return "WAVE SUPPORTED" if all(b >= 5 and e >= historical / 2 for _, b, e in z) else "HISTORICAL SIZE EXCLUDED" if all(a >= 3 for a, _, _ in z) else "INCONCLUSIVE"


def selection(Z, sign, kind=("iso", "non")):
    N = total(Z, sign, kind)
    v = [fitted(N, r, d)[1] for r, d in VARIANTS]
    rows = [(q["locked"], float(np.hypot(q["error"], SYSTEMATIC))) for q in v]
    out = dict(variants=v, locked_range=[min(a for a, _ in rows), max(a for a, _ in rows)], minimum_exclusion=min((HISTORICAL - a) / s for a, s in rows), result=decide(rows))
    if kind == ("iso", "non"):
        p, q = fitted(N)
        Q = inject(Z, sign, HISTORICAL)
        q2 = fitted(sum(x["cells"] for x in Q))[1]
        s = summary(per_file(Z, sign, p, N))
        out |= dict(historical_pipeline=s, reproduced="REPRODUCED" if abs(s["data_locked"] - s["model_locked"]) <= 0.04 and s["correlation"] >= 0.85 else "NOT REPRODUCED",
                    injected=HISTORICAL, recovered=q2["locked"] - q["locked"], injection_valid=bool(0.10 <= q2["locked"] - q["locked"] <= 0.15))
    return out


def pairpt(folder, labels):
    D = [load(Path(folder) / f"{l}.npz") for l in labels]
    return tuple(sum(d[f"20_10_{k}_os"] for d in D).sum(1).astype(float) for k in ("iso", "anti"))


def evaluate(old, new, old_iso, new_iso, work, paper=None):
    out = {}
    for name, sign, kind in (("same_sign", "ss", ("iso", "non")), ("opposite_sign", "os", ("iso", "non")), ("opposite_sign_non_isolated", "os", ("non",))):
        out[name] = selection(new, sign, kind)
    rng = np.random.default_rng(20261226)
    m = [pipeline(mixed(f, rng))[0] for f in work]
    out["mixed_events"] = dict(files=m, median={k: float(np.median([r[k] for r in m])) for k in m[0]})
    n, hf = new_iso
    fits = [isolated(n, hf, d, wave()[:1]) for d in (1, 2, 3, 4)]
    out["isolated"] = dict(fits=fits, result=decide([(f["amplitude"][0], float(np.hypot(f["error"][0], ISO_SYSTEMATIC))) for f in fits]))
    a, b = fitted(total(old, "os"))[0], fitted(total(new, "os"))[0]
    c, d = Isolated(*old_iso, 1.0), Isolated(n, hf, 1.0)
    out["predictive"] = dict(full_selection=predictive(a, b, "plane"), isolated=predictive(c, d, "isolated"))
    out["collective_levels"] = dict(full_selection=combs(b, "plane"), isolated=combs(d, "isolated"))
    if paper:
        r = {}
        for label, z in (("with_Z", True), ("without_Z", False)):
            q = crosssection.run(paper, "e", z=z)
            ok = all(f["p"] > 0.01 for f in q["fits"])
            r[label] = q | dict(described=ok, result=decide([(f["locked"], f["locked_error"]) for f in q["fits"]]) if ok else "INCONCLUSIVE (background not described)")
        out["dielectron"] = r
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "choose":
        FILES.write_text(json.dumps(choose(), indent=1) + "\n")
    elif mode == "fetch":
        fetch(sys.argv[2])
    else:
        B = AUDIT / "prospective/pairpt"
        if mode == "rehearse":
            W = Path(sys.argv[2])
            half = [[f"{p}{i:02d}" for p in "HG" for i in r] for r in (range(3), range(3, 6))]
            r = evaluate(*(planes(AUDIT / "development/plane", h) for h in half), *(pairpt(B, h) for h in half), [W / f"{l}_full.npz" for l in half[1]])
        else:
            W = Path(sys.argv[2])
            labels = [f"{p}{i:02d}" for p in "HG" for i in range(6, 12)]
            r = evaluate(planes(AUDIT / "development/plane", OLD), planes(AUDIT / "validation/plane", labels), pairpt(B, OLD[4:]), pairpt(AUDIT / "validation/pairpt", labels), [W / f"{l}_full.npz" for l in labels], sys.argv[3])
        Path(sys.argv[-1]).write_text(json.dumps(r, indent=1) + "\n")
