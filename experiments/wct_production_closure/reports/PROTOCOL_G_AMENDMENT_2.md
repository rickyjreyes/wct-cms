# Protocol G, Amendment 2: mesh extrapolation and mode labels

Written after the repaired solver (Amendment 1) had finished the frozen runs at h = 0.2.

**Result at the frozen settings: G1 and G2 fail.** All six ratios of G1 miss (0.8 to 2.5 times the prediction, or undefined), and the residuals of G2 are 0.05 to 0.7. The runs and [their score](../../../audit/2026-12-31-production/verdicts/G1_G2.json) are kept.

Two causes, both numerical:

1. **The mesh is too coarse for large rings.** At h = 0.2 the mesh pins the ring and shifts ω² by about −1 to −3 × 10⁻⁵. At n = 20 the two-wave levels are only 3 to 9 × 10⁻⁵. The earlier study met the same effect and extrapolated in h²; I failed to put that into the freeze.
2. **Some "lowest levels" are light waves of the finite box.** At n = 10 the values listed for 3⁻ and 3⁺ are the same at x = 1 and x = 3 to six digits. They belong to the box, not to the ring.

**What changes.** `charged_scan.py` runs h = 0.2, 0.16 and 0.125 and extrapolates in h². A mode counts as a ring mode by its matter share. Windings, couplings, predictions and tolerances of G1 to G4 stay as frozen; the score is labelled "amended".

**One added comparison, G1b:** the shift itself, [ω²(x) − ω²(0)] / predicted, for each of the four levels. Mesh pinning mostly cancels in it. Accept: within 5% of 1 at n → ∞. This is **not blind**: at n = 14, h = 0.2, x = 1, I had already seen 1.02, 1.01, 0.97 and 0.96.

**Also disclosed.** While looking for the search efficiency in the CMS paper (arXiv:2410.09164) I saw the observed count of one bin (one event, 0.4 ± 0.2 expected). It is not used anywhere.
