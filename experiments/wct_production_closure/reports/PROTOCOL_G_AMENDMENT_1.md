# Protocol G, Amendment 1: a missing face on the axis

**What went wrong.** The frozen solver `coupled_ring.py` leaves out the small disc between the symmetry axis and the first mesh point when it adds up magnetic energy. Photon flux could then pass through the ring at no cost. With charge switched on, the static solution never converged: after 60 steps the residual force was 1.1 to 1.2 and the energy had dropped by 175 to 185 units, where the magnetic self-energy is about 7 per unit of x.

**What was run before I noticed.** n = 10 at x = 1 and x = 3. Both runs are kept in [charged/failed_no_axis_face](../../../audit/2026-12-31-production/charged/failed_no_axis_face). By the rule in the protocol, G1 to G4 count as **not passed at the frozen settings**.

**What changes.** `coupled_ring_fixed.py` adds that one face for perturbations without angular dependence. Runs without charge do not change (n = 10: identical to every digit printed). Predictions, tolerances, windings, mesh and couplings stay as frozen. All later results are labelled as amended runs.

**What I had seen when writing this.** The two failed runs, and test runs of the repaired solver at n = 10 (levels 2⁺ and 2⁻ at x = 1 and 3). At x = 1 the shift of 2⁻ against 2⁺ was −0.089 at n = 10; the prediction for n → ∞ is −0.067.
