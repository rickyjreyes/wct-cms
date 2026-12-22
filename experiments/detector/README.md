# Can detector information isolate the CMS dimuon waveform?

**INSUFFICIENT_EXPERIMENTAL_DATA.** Four reconstructed simulation samples show substantial trigger and composition dependence. None of the constraints assembled here bounds the projection of the total accepted continuum tightly enough to test the physical origin of the residual. This leaves open both a background explanation and a genuine modulation.

Richard J. Reyes's [CMS analysis](../../WCT_CMS_Cross_Period_Replication_2026-08-28.tex), [G2 record](../../docs/CMS_RUN2016G_FILE2_PHASE_LOCK_RESULT_2026-08-31.json) and [PR 18](https://github.com/rickyjreyes/wct-cms/pull/18) define the provenance. This supplement uses main 3746267 and preserves all previous results. No new smooth-family search. We use the archived September reference B only to measure sensitivity. The waveform is t = cos(7.025825825825827 ln(m/GeV) − φ), φ = −0.2313916852932179, positive alternative. G2 historical Δχ² = 126.2832399542, September reference 126.275001. PR 18 reproduces the split by changing CPU dispatch. All four replayed opposite-sign (OS) histograms agree bin for bin with September. H1 searched frequency, H2 and G1 informed phase. Applying the final lock across all four here is retrospective.

## What the detector simulations establish

![Simulated OS spectra with and without example trigger requirements](components.png)

For file f and reconstructed bin i a physical prediction requires

ν_fi = L_f Σ_p ∫ dσ_p(u) P_f(accepted, reconstructed in i | u,p) + F_fi.

Here p indexes disjoint production sources, u includes kinematics and pileup, and F covers misidentification after subtracting overlap. The joint probability contains fiducial acceptance, reconstruction, tight identification, correlated trigger paths with prescales, and migration. For multiple pairs use expected multiplicity in place of probability. The four NanoAODSIM slices below propagate simulated reconstruction and selection directly. They cover only parts of this equation.

| CERN record | Process | Events | Selected OS | Also example HLT | Median absolute log mass shift for matched pairs |
|---|---|---:|---:|---:|---:|
| [35631](https://opendata.cern.ch/record/35631) | DY 10–50 |50000|2022|1139|0.00690|
| [35669](https://opendata.cern.ch/record/35669) | DY above 50 including Z tails |50000|1286|1112|0.00777|
| [63164](https://opendata.cern.ch/record/63164) | muon-enriched QCD 15–20 |10720|22|7|0.00835|
| [63174](https://opendata.cern.ch/record/63174) | muon-enriched QCD 170–300 |50000|1064|616|0.00946|

[Templates](templates.csv) use signed generator weights within samples. Counts above and [migration](migration.csv) are unweighted. Bin indices start at zero, generator under/overflow −1/350. Distinct nonnegative generator links and positive generator mass define matched pairs. Migration is conditional on reconstructed selection, so lost pairs are absent. The illustrative OR of DoubleMu0 and Mu17_TrkIsoVVL_Mu8_TrkIsoVVL with and without DZ changes the low-DY cosine mean from 0.1828 to 0.1938. This is a stress test, never imposed on data. In the higher QCD slice 967 pairs have a muon with flavour code 4 or 5 and 244 have an unmatched leg. These overlapping proxies cannot measure the fake rate. [Full results](components.csv).

The [CMS DY measurement](https://cms-results.web.cern.ch/cms-results/public-results/publications/SMP-17-001/index.html) cannot directly normalize these file prefixes with different fiducial cuts. The [Z tight-ID summary](https://opendata.cern.ch/eos/opendata/cms/corrections/jsonpog-integration-summary/summaries/MUO_2016postVFP_UL_muon_Z.html) starts at 15 GeV. Between 72.9% and 77.6% of OS pairs have a lower leg below 15. The [J/ψ summary](https://opendata.cern.ch/eos/opendata/cms/corrections/jsonpog-integration-summary/summaries/MUO_2016postVFP_UL_muon_JPsi.html) covers tight ID relative to tracker muons from 2 GeV. Neither ID ratio supplies the inclusive dimuon stream response.

Missing inputs include file-prefix exposure by lumisection and path, trigger overlap and leg efficiencies, pileup reweighting, complete matched cross sections and filter efficiencies, sub-10 GeV continuum, quarkonium yields and radiative tails leaking past masks, and independently measured fake and heavy-flavour transfers. A shared calibration covariance Σ would propagate through response Jacobian J as JΣJᵀ plus finite-simulation and control terms with overlap accounted for. No justified joint Σ was recovered. Adding simulated events alone cannot identify these transfers. No absolute sum of templates is presented.

## Exact sensitivity bounds

![Projection budgets and conditional fits](sensitivity.png)

Use the 287 unmasked log centres z. Let v = t − mean(t), w = v/(vᵀv), A = wᵀ(N−B)/√B with division inside the product. For fractional error f = δB/B define c_i = w_i√B_i. Then the amplitude shift is cᵀf. This is exact for the fixed reference, before any refit. Thus

- |cᵀf| ≤ Σ |c_i|ρ_i if |f_i| ≤ ρ_i. Choosing the signed corners attains the bound for symmetric boxes with ρ_i ≤ 1.
- |cᵀf| ≤ ||c||₂ ||f||₂. For f = Dq, ||q||₂ ≤ r the exact support is r||Dᵀc||₂. A covariance alone needs a coverage model to define r.
- Write f = chord + g. Subtract c's affine moments from its endpoint weights to obtain a annihilating constants and z. Integrating twice gives cᵀg = ∫ K(u) f″(u) du with K(u) = Σ a_i max(z_i−u,0). Hence ε ≤ |cᵀchord| + ||K||₂ ||f″||₂. Equality in the curvature term is possible with f″ proportional to K. Integrating each linear segment squared uses h(L²+LR+R²)/3 including mask gaps. Without endpoint information an affine error costs zero curvature. Masking leaks smooth modes into the cosine through the nonzero weighted moments. A smoothness label supplies no numeric bound.

| File | A | Box multiplier | Minimum uniform budget | Minimum curvature norm with zero endpoints |
|---|---:|---:|---:|---:|
| H1 |0.7512|8.386|8.96%|1.363|
| H2 |0.9393|11.234|8.36%|1.295|
| G1 |0.9271|10.932|8.48%|1.099|
| G2 |0.9708|10.757|9.02%|1.164|

[Bounds](bounds.csv) describe explaining the entire scalar projection without noise. G2 would require 21.19% peak fractional distortion for the particular full shape A t/√B. The smaller box optimum uses signs only. Neither is an estimate of detector error or a discovery threshold.

[Shared-shape optimization](shared.csv) minimizes ρ subject to −1 ≤ f_i, |f_i| ≤ ρ and |Cf−A| ≤ z SE with rows c padded by zeros. Exact equality requires 66.13% because nearly parallel rows must reproduce even noise differences. Allowing 2.498 conditional SE per file (four two-sided Bonferroni intervals) reduces this to 7.05%. This demonstrates sensitivity to noise. The optimizing bin vectors have no physical certification and match only projections. A physical exclusion requires an externally justified upper support below a calibrated lower signal bound.

## Joint likelihood and event diagnostics

[Data](https://opendata.cern.ch/record/30555) and [second period](https://opendata.cern.ch/record/30522) use first 100000 events per file before certification, tight muons pT ≥ 4 GeV and |η| ≤ 2.4, all pairs, 350 log bins from 2 to 120 GeV. For each event sum w_i/√B_i over its accepted pairs separately by charge. Summing these vectors and subtracting wᵀ√B from OS gives [scores](scores.csv). The [covariance](covariance.csv) is n times sample covariance of event vectors including zeros. This captures same-event OS/SS dependence conditional on B. Disjoint file sampling is assumed, with no claim of independent detector systematics.

The [joint model](joint.csv) minimizes (y−As−Xβ)ᵀV⁻¹(y−As−Xβ), s repeating (1,0). File-specific B sets the response weights. With whitened signal b and whitened nuisance projector P, identifiable information is ||(I−P)b||². A common OS nuisance parallel to s makes this zero. A shared Gaussian error with externally known SD τ would add τ²ssᵀ to V by profiling a quadratic penalty. The conditional SE then grows from 0.0423 to 0.2044 at hypothetical τ = 0.2. The known-OS estimate 0.8969 assumes a common Pearson amplitude, with free same-sign (SS) means. Transfer scenarios force the OS nuisance to equal 0.5, 1 or 2 times the SS score. No control establishes these ratios. The empirical B uses the same events and its uncertainty is excluded. A physical shared production amplitude would need a response-derived s. This is a projected likelihood, with the full detector likelihood blocked.

[Unbinned loss](likelihood.csv) uses a density constant in log mass inside each baseline bin times 1+A cos(kz−φ)/√B_i, normalized over retained intervals by exact cosine integrals. A is restricted to [0,2] for this diagnostic. G2 peaks at 0.993. This pair composite likelihood ignores dependence in its curvature. No likelihood-ratio calibration follows.

[G2 raw moments](moments.csv) differ for OS versus SS by 0.0639, lower pT below versus above 15 by 0.1176 and both |η| below 1.2 versus other by 0.0933. [Contrasts](contrasts.csv) use event influence sums and two-sided normal approximations multiplied by 12 for this diagnostic family. Different mass spectra alone can cause these differences. SS pairs share events, and sidebands can contain the waveform. Neither provides an independent signal-free background here.

## Theory and calibration decision

Reviewed Richard J. Reyes's [math](https://github.com/rickyjreyes/math) F09 rank argument, [eigen](https://github.com/rickyjreyes/eigen) dilation obstructions, [wct-pde](https://github.com/rickyjreyes/wct-pde) finite-k analysis, [wct-fem](https://github.com/rickyjreyes/wct-fem) boundary-value tests and [geometry spectral bridge](https://github.com/rickyjreyes/geometry_of_resonance/blob/main/docs/SM_V18_SPECTRAL_BRIDGE_AUDIT.md). Rank reasoning applies after specifying the measured response. The 11 by 31 system has different observables. PDE regularity and FEM convergence do not constrain detector curvature. The spectral bridge records fitted inputs. No reviewed result fixes a CMS cross section, energy scaling, charge contrast or efficiency norm. The scale ratio exp(2π/k) follows algebraically from the lock. Treat any extra scaling rule as a new hypothesis.

| Analysis | Calibrated global p | Discovery Z | Reason |
|---|---|---|---|
| Historical G2 | unavailable | unavailable | background uncertainty unresolved |
| Four-file fit | unavailable | unavailable | shared nuisance and historical reuse |
| Independent validation | untested | untested | eligibility and calibration pending |

No supported global 5σ claim. No physical injection power, coverage, false-positive rate or extreme-tail extrapolation was computed. A historical calibration would have to replay H1 boundary handling and 1000-frequency search, subsequent selection, phase construction, all background decisions and any diagnostic-driven changes. Unknown selection history precludes certifying that replay.

## Prospective protocol, currently closed

The filenames 718C97EB-8F87-E644-9371-E04760201AE4.root and 790F8A75-8256-3B46-8209-850DE0BE3C77.root were located in metadata only. No candidate events were opened here. Absence of a filename elsewhere in tracked main cannot certify prior noninspection. Require independent custody logs, no historical overlap by event ID, and a signed file list with checksums. Exclude ambiguous candidates. Label as archival holdout if previously released.

Before access, lock exposure, all response matrices and their auxiliary likelihoods, independent control splits, cuts and masks above, amplitude mapping, software environment, stopping rule and the single joint positive profile statistic q = 2(log L_max − log L_zero), zero at a negative unconstrained estimate. Validate on blinded event-level null and injected samples spanning response uncertainties, with predeclared coverage and size criteria. Include control fluctuations, detector correlations, fitting and all selection in each trial. Require valid nuisance-uniform calibration, report exceedance uncertainty and compare a conservative global p upper bound to 2.87 × 10⁻⁷. Archive protocol and validation before a single unblinding. No retuning after access. This document does not certify a complete freeze.

## Reproduction from repository root

Python 3.12, awkward 2.15.1, numpy 2.3.5, uproot 5.7.9, scipy 1.17.0, pyarrow 27.0.0, matplotlib 3.10.8 and curl. Use a clean isolated temporary filesystem. CERN range reads validate intervals, without whole-file verification. First MC file per record, capped at 50000 entries. Verify filenames against components.csv before replacing outputs. CPU differences can trigger the histogram assertion.

```bash
python -m pip install -e . pytest awkward==2.15.1 numpy==2.3.5 uproot==5.7.9 scipy==1.17.0 pyarrow==27.0.0 matplotlib==3.10.8
git fetch origin refs/pull/18/head
git show 43397710bcc4bdda034d08c40dbbd8f7dde46eaf:experiments/identifiability/remote.py > /tmp/remote18.py
export PYTHONPATH=src
python /tmp/remote18.py
for r in 35631 35669 63164 63174; do python experiments/detector/mc.py "$r"; done
python experiments/detector/study.py
python experiments/detector/components.py
python -m pytest -q
```

## Historical trigger replay

An additional direct CERN read of the four historical prefixes retrieved event identifiers and all stored bits beginning HLT_DoubleMu, HLT_Dimuon, HLT_Mu17_TrkIsoVVL or HLT_Mu17_Mu8. All certified (run, luminosityBlock, event) tuples were unique within and across files. Histograms again matched exactly. This supports disjoint sampling but cannot rule out shared calibration errors.

![Fraction of selected pairs with shared trigger bits by mass](trigger.png)

| File | Retained OS pairs | Either shared isolated path | Three-path simulation proxy | Any inspected bit |
|---|---:|---:|---:|---:|
|H1|11908|4436 (37.25%)|4517|7560|
|H2|21835|7789 (35.67%)|7996|13569|
|G1|20893|9758 (46.70%)|unavailable|15488|
|G2|20330|9860 (48.50%)|unavailable|15855|

The two common bits are Mu17_TrkIsoVVL_Mu8_TrkIsoVVL and its DZ variant. DoubleMu0 is absent from both G schemas. Missing values cannot be assigned zero. Even in H, adding DoubleMu0 covers only 81 and 207 extra pairs. The three-bit simulation selection cannot stand in for inclusive DoubleMuon. The inspected paths are a subset. Event bits can fire for other objects, and these conditional fractions give no denominator for estimating efficiency before stream acceptance. Display groups up to eight adjacent retained bins, breaking at gaps.

[Path counts](path_counts.csv) overlap. [Joint summaries](trigger.csv) compare the raw frozen cosine for common-bit pass versus remaining pairs. Pass means are higher in all four files by 0.051 to 0.072. Event-clustered influence differences use the same method as contrasts.csv, with Bonferroni adjustment across these four comparisons only. This diagnostic was developed after inspecting branch availability. Different mass distributions can explain unequal means. These p values cannot be used for signal inference.

For bookkeeping only, allocate each bin's fixed-reference contribution w_i(N_i−B_i)/√B_i in proportion to the observed pass and remaining pair counts. This implicitly shares fractional residuals within a bin by construction. The G2 split of 0.5204 and 0.4504 cannot show separate replication or causal attribution. Without independent trigger efficiencies the split is nonunique. No candidate holdout was accessed.

To reproduce this extension use the environment above and run from the repository root. These commands also populate the historical caches used by study.py.

```bash
for f in H1 H2 G1 G2; do python experiments/detector/mc.py "$f"; done
python experiments/detector/triggers.py
python -m pytest -q
```
