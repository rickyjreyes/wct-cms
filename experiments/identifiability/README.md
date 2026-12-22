# Can the CMS dimuon data isolate the locked component?

**NON_IDENTIFIABLE under smooth-background uncertainty.** The locked residual repeats. The selected spectra alone cannot separate it from a common continuum or acceptance error. A fixed finite-dimensional continuum makes amplitude estimation possible conditionally. The data lack independent constraints to justify that restriction at discovery precision. No defensible global 5σ result follows. This conclusion leaves the physical origin open.

![Comparison across the retained mass bins](comparison.png)

## Evidence and numerical reconciliation

Base 3746267c1b380d698a6667b6e52c210b313573cd. [Inventory](input.sha256) covers all 186 tracked files and [history](history.txt) lists 80 main-line ancestry commits. The substantive review used the [TeX manuscript](../../WCT_CMS_Cross_Period_Replication_2026-08-28.tex), source, freezes, summary records, [September counterexamples](../../docs/CMS_INDEPENDENT_ADVERSARIAL_AUDIT.md), [October controls](../../docs/CMS_EXECUTION_2026-10-15.md) and [precision investigation](../../docs/CMS_VERIFIED_ROOT_CAUSAL_PROBE_20261015.md). Inventory does not imply independent validation of every artifact.

H1 rejected an earlier boundary solution and searched 1,000 points from 3.1 to 80. The candidate freeze afa8790 preceded H2 (eeab1a0). G1 freeze 2de48dc preceded dd475d7. The G2 lock (685553b, 3e7a9f1 before 97e1135) used the H2/G1 circular mean. The root manuscript covers the first three steps. The G2 result is in the separate [record](../../docs/CMS_RUN2016G_FILE2_PHASE_LOCK_RESULT_2026-08-31.json). These are analyses of CMS Open Data by Reyes and repository replays, without independent detector confirmation.

| Score | Historical | CERN default / audit | CERN with AVX512F disabled |
|---|---:|---:|---:|
| H1 maximum |75.7616|75.761171|75.761634|
| H2 fixed frequency |118.9148|118.941197|118.914834|
| G1 fixed frequency |115.8921|115.880744|115.892103|
| G2 positive locked |126.2832399542|126.275001|126.283240|

Read CERN [30555](https://opendata.cern.ch/record/30555) and [30522](https://opendata.cern.ch/record/30522) by file prefixes and HTTP byte ranges. Full-file downloads were stopped after range access succeeded. This execution checks range headers for remote intervals and compares derived vectors with the archives. Whole-file checksums come from the October audit only. First 100,000 entries each before MuonPhys certification, tight muons with pT ≥4 GeV and |η|≤2.4, all opposite-sign pairs, 350 logarithmic bins from 2 to 120 GeV, frozen masks and 287 retained bins. All four default mass vectors match the September arrays exactly.

Reusing **the same cached input branches** in fresh Python processes and disabling NumPy AVX512F reproduces all four historical scores to published precision. [G2](dispatch.csv) changes 4,547 of 45,803 masses by at most 0.02553773 GeV, exactly the earlier discrepancy signature. Histogram L1 distance is four counts. [Scores and vector hashes](scores.csv) include a further reduced instruction set. CPU dispatch during reconstruction suffices to reproduce the split here. The historical machine configuration and particular arithmetic instruction remain unknown. All scores were calculated in the default process. The scientific outcome is insensitive to this split.

## What would make the waveform identifiable?

Let t = cos(7.025825825825827 ln(m/GeV) − φ), φ = −0.2313916852932179 and A positive. The historical regression fits an intercept and A to Pearson residuals after iterative degree-7 fitting. In a Poisson mean model μ = B + A√B t, define B′ = μ. Wherever B′ is positive, a smooth B makes B′ smooth too. Then (B,A) and (B′,0) yield identical count laws. Even a shared multiplicative efficiency can absorb a common modulation if unconstrained. No test can distinguish identical laws with power above its size. This proof applies to the broad class, without claiming every such function describes CMS.

For a restricted model whiten the signal derivative and nuisance Jacobian by the inverse covariance square root, giving s and X. Profiling the quadratic loss over nuisance coefficients leaves M = I − XX⁺. Local information is sᵀMs and the amplitude estimate is sᵀMz/(sᵀMs) for whitened residual z. Positive information is necessary for regular local estimation. It cannot establish global uniqueness. Independent control data can add rows to X and constrain nuisance directions if their transfer is known.

The [projection check](projection.csv) fixes the archived G2 scale, uses white Pearson noise, an intercept and √B times a log-continuum basis. Information relative to intercept-only is 72.82% for degree 7, 21.66% for degree 12 and 0.82% for 16 unpenalized cubic spline basis functions. Signed estimates are 0.925, −0.538 and 1.921 respectively. The spline standard error is 0.954. Negative estimates count as zero positive evidence. These are tangent diagnostics, distinct from nonlinear refits.

For pseudo-sidebands fit the nuisance on |t|<0.5 only. Apply R = I − X(X_keep)⁺ S to both data and template, where S selects those rows. The contrast RᵀRt/||Rt||² propagates reuse of the same rows. Its inverse white variance relative to intercept-only falls to 55.0%, 2.82% and 0.082%. Nodes are signal-poor, never assumed signal-free. The removed resonance windows cannot supply a pure continuum control. Orthogonalizing the background against t by fiat would assign every aligned background error to signal.

## Blinded recovery and calibration

Seed 20261221. Four archived G2 [generating means](../../audit/2026-09-06/attacks/background_means.npz), each with 1,000 independent Poisson trials at each of A = 0, 0.5, 1. Inject A√B7 t on retained bins in common reference units. Randomize order and pass counts alone with fixed analysis inputs to the scorer. Save [scores](blind.csv) before applying the [key](truth.csv). This is algorithmic label blinding on previously inspected data. No external custodian or fresh experimental holdout was used. Refit the clipped degree-7 model on every trial. Six additional linear contrasts condition on the archived scale. Zero means no explicit injection. Flexible means estimated on G2 may incorporate the very structure under study.

| Generator | G2 hits / 1000 | Add-one p | False positive D7 / envelope | Envelope power A=.5 / 1 | Unit response | Unit bias | 95% coverage at A=1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Degree 7 |0|.0010|.076 / 0|0 / 0|.861|−.141|.624|
| Smoothing spline s=1 |673|.6733|1 / .030|.992 / 1|.833|+.845|1|
| Poisson polynomial 12 |811|.8112|1 / .034|1 / 1|.846|+.887|1|
| Penalized spline 16, .1 |393|.3936|1 / .004|.986 / 1|.829|+.782|1|

[All tails](tails.csv) use the one-sided observed amplitude and exact one-sided 95% binomial upper limits conditional on each generator. The historical and audit G2 amplitude thresholds give identical hit counts. For zero hits the upper limit is .00299. At 1,000 trials the largest binomial standard error is .016. The largest add-one p across these four fixed scenarios is .8112. This envelope is a sensitivity diagnostic. Data-dependent generator construction, historical search and physical uncertainty prevent a global interpretation.

[Recovery](recovery.csv) uses first 500 zeros per family for calibration and last 500 trials per cell for evaluation. Thresholds are empirical 95th percentiles under D7 or the largest across families. Rates have conditional standard error ≤.0224 excluding threshold uncertainty. Response subtracts the corresponding mean zero score and divides by injection, implying 14–17% unit absorption. Bias includes the baseline offset. Translate the envelope of the 2.5th and 97.5th zero quantiles around each estimate by subtracting the upper and lower quantiles respectively. Poor D7 coverage shows this candidate interval cannot be trusted. Worst-case thresholding loses all measured power for unit injections on D7. A single threshold cannot repair the decomposition.

![Operating characteristics](power.png)

## Selection and shared error

[Restricted replay](selection_summary.csv) and [raw trials](selection.csv), seed 20261222. In 500 four-file trials per family and nuisance setting, repeat the H1 scan, fit H2/G1 phases at that simulated winner, take their circular mean and score G2 with the positive constraint. Only simulations reselect. The observed lock stays unchanged. At zero shared error the H1 scan and terminal G2 add-one tails respectively are .002/.002, .002/.539, .868/.960 and .641/.395 in table order. These are separate marginal endpoints. No product or joint discovery statistic is inferred. The scan captures the documented grid, excluding earlier human selection of cuts, grid boundaries, backgrounds and which analyses to pursue. That missing decision rule prevents a full retrospective global p-value. The prospective G2 test itself conditions on the prior lock.

[Residual correlations](correlations.csv) across mass bins are .48–.66. They describe shape similarity, not sampling covariance. Model a shared zero-mean normal shift along t with SD τ in Pearson units, inducing cross-file covariance τ²ttᵀ. At illustrative τ=.25, terminal p ranges from .002 to .768. This stress parameter is unmeasured. The October event audit finds no duplicate event keys across files, but multiple pairs per event, trigger and reconstruction effects remain. Independent-bin Poisson trials omit that clustering. The October cluster bootstrap supports positive conditional D7 amplitudes. G2 same-sign D7 amplitude .422 falls to .103 at degree 12. This control has different composition and lacks a validated transfer factor. The archived 1,800-row condition study found 12/12 positive D7 nominal results and appreciable spline absorption. A separate pooled-shape null missed the minimum observed strength in 200 trials. These favorable checks coexist with the background counterexamples.

## Physical interpretation

A defensible count model integrates process yields through acceptance, trigger, reconstruction and mass migration by period, adding data-constrained nonprompt and misidentification contributions. Include Drell–Yan, heavy flavor and resonance tails, with process normalization and correlated shape uncertainties. The [CMS Drell–Yan measurement](https://cms-results.web.cern.ch/cms-results/public-results/publications/SMP-17-001/index.html) and [muon performance study](https://cms-results.web.cern.ch/cms-results/public-results/publications/MUO-21-001/index.html) motivate response and efficiency measurements. Neither supplies a matched prediction over this entire inclusive selection. No polynomial degree or smoothing penalty here has that independent physical justification. The October study found poor blocked extrapolation for degree 12. Even omitting it leaves substantial spline counterexamples. Their ability to absorb signal also prevents declaring the effect spurious.

A decisive test needs an unseen sample with matched trigger-object efficiencies, transfer-constrained control spectra and a validated detector-folded prediction with covariance, all fixed before unblinding. The required empirical condition is a bound on continuum error projected onto the locked template. Existing artifacts supply no such bound. Additional D7 trials alone cannot establish it.

## Reproduction

From the repository root in a clean environment with the project dependencies, pytest and optional pyarrow for CERN access. Here Python 3.12, NumPy 2.3.5, SciPy 1.17.0, awkward 2.15.1, uproot 5.7.9 and pyarrow 27.0.0 were used. Use a dedicated temporary environment with no stale /tmp/cms_* arrays. CPU comparisons require supported x86 features. Run the optional block first to include CERN rows. The archive alone suffices for the simulations.

```bash
D=experiments/identifiability
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1
sha256sum -c "$D/input.sha256"
# Optional CERN block
python "$D/remote.py"
CMS_REUSE=1 python "$D/remote.py"
CMS_REUSE=1 CMS_SUFFIX=_avx2 NPY_DISABLE_CPU_FEATURES=AVX512F python "$D/remote.py"
CMS_REUSE=1 CMS_SUFFIX=_reduced NPY_DISABLE_CPU_FEATURES=AVX512F,AVX2,FMA3 python "$D/remote.py"
python "$D/precision.py"
# Archive and simulation block
python "$D/run.py"
python "$D/selection.py"
python -m pytest -q
```

The scripts regenerate local tables and figures in place. The network reader uses available local CERN file prefixes if present. Cached event inputs are transient. No ROOT files are committed. The full-file verifier remains a separate stronger provenance check.
