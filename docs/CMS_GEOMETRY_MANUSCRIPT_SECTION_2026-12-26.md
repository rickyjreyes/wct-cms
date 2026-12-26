# Manuscript section: test of density-weighted rest energy on the CMS dimuon spectrum

### Method

We tested whether the operator H_γ = −∂_s² + (2/3)(κ² + τ²), with E_0 = ħc√λ and k_n = 2πn/|β ln(λ₂/λ₁)|, predicts the log-periodic residual reported in CMS
opposite-sign dimuon data (k0 = 7.026 in ln m, φ0 = −0.231). Assignments of states, curves, polarization, β and n were fixed before the
eigenvalues were computed. Because m = E_0/c², β = 1/2. The factor 2/3 is the average of the Frenet connection over an unpolarized spin-1 field. Unbound dimuon pairs have no closed curve and hence no discrete spectrum. For the vector
quarkonia the curves are the circular lines of the spin-magnetization current, with densities from the Cornell potential [Eichten and Quigg 1995].

The empirical test used twelve CMS Run2016G/H files selected by a hash rule and not opened before the protocol, code and thresholds were
published in the repository. The background was CMS Drell–Yan simulation, corrected in pair transverse momentum at the Z peak, plus a heavy-flavour template from
anti-isolated muons and a low-order polynomial correction.

### Results

The J/ψ–Υ(1S) pair gives k = 7.92, 13% above k0. The computed energies, 1.10 and 2.42 GeV, are 0.35 and 0.26 of the measured masses, and the logarithmic ratio is 0.79 instead of 1.12. The operator does not yield a mass ratio √6: λ₂/λ₁ = 6 has no solution on a
circle for a spin-1 field in any polarization. A single closed curve cannot produce a geometric progression, since λ_{m+1}/λ_m → 1.

The residual recurs in all twelve files under the original degree-7 polynomial background (8.6 to 12.1 standard errors). With the simulation-based background the amplitude at k0 and φ0 is 0.4 ± 0.4 (stat) ± 3 (syst) %, compared with 12.3% in the
historical residual, which is excluded at 3.9σ. This holds for isolated pairs, 13% of the historical selection. Applied to a model spectrum without a wave, the degree-7 polynomial returns an amplitude of 33.5%; the data give 31.1 ± 0.8%. A wave at the geometric frequency improves the prediction of new data less than 27.5% of
arbitrary frequencies do, and no line appears at 2.42 GeV. A test on the unfolded CMS cross section was inconclusive because our frozen template omitted photon radiation; a post-hoc correction gives −2.6 ± 2.4%.

### Conclusion

The CMS residual is a reproducible property of the spectrum analysed with a rigid polynomial background. It is not predicted by density-weighted geometric rest energy and
winding with the assignments tested. The relation λ = ⟨|R'|²⟩ + (2/3)⟨κ² + τ²⟩ is an identity for any eigenfunction and is not evidence of a physical spectrum.
A future test would need, fixed in advance, a physical curve for the measured states, a rule for n, and absolute energies.

*Limitations.* The geometric calculation is retrospective. The new files come from the same detector and data-taking periods. The amplitude depends on the muon thresholds (2.9 to 4.0% for 25/15 GeV). Non-isolated pairs were tested only through the opposite- to same-sign ratio, after the fact.

Figures 1 to 5: `audit/2026-12-26-geometry/figures/`.

## Addendum: general geometries and the full selection (Protocol C)

**Scope of the negative result.** The failure above concerns one assignment: circular current lines and the pair J/ψ–Υ(1S). The operator, its dilation law and the conditional winding relation are mathematical statements and are unaffected. By the dilation law, two states whose curves have
equal shape give k = 2π/ln(size ratio) for any torsion, polarization and mode, so the result extends to every pair of similar curves with the same sizes. Quark orbits with strongly varying curvature in three published potentials gave no pair near k0 in all three.

**√6.** The ratio √6 is impossible for a spin-1 field on a circle but occurs elsewhere: exactly for the first two modes of a loop under binormal flow, ω ∝ n√(n² − 1). The next interval of that system is 1.83, so it does not produce a repeated logarithmic period, and its frequency (k = 7.013) predicts new
data no better than 36% of arbitrary frequencies.

**Full selection.** The frozen test covered same-sign, opposite-sign and non-isolated pairs in twelve further files. With free distributions of the pair-momentum variable ln(pT₁pT₂) and of the angular variable, and smooth correlations, the amplitude at k0 and φ0 is +0.7 ± 0.2 ± 2% (opposite sign) and
+0.1 ± 0.2 ± 2% (same sign); the historical 12.3% is excluded at ≥ 5.0σ in all 15 fits, and an injected wave of that size is recovered. The same model, without structure in mass, returns 9.6% (data 11.2%) and 9.3% (data 9.6%) through the historical degree-7 procedure.
We conclude that the historical residual is produced by momentum thresholds and pair kinematics together with the rigid background.

**Cross section.** With dressed leptons the simulated Drell–Yan spectrum describes the published dimuon (χ² = 4.0/15, known beforehand) and dielectron (20.6/20) cross sections. The dielectron amplitude, +0.9 ± 2.6%, excludes the historical size at 4.3 and 4.5σ for two background degrees but at 2.8σ
for the third, so this frozen test is inconclusive.

None of the 16 geometric frequencies or 12 level sequences improved the prediction of new data beyond arbitrary choices. This does not refute the general framework, which makes no CMS prediction until the curve, polarization, modes and observable are fixed by independent physics.

Figures 6 to 8: `audit/2026-12-26-geometry/figures/`.
