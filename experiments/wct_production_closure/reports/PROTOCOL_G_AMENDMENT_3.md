# Protocol G, Amendment 3: one finer mesh for the uncharged rings

Written before any run at h = 0.1 existed.

**Result under Amendment 2 as written: G2 fails without charge.** The misfits extrapolate to +0.024 (3⁺) and +0.021 (3⁻); the tolerance is 0.02. With charge they pass. This score stays in [amended.json](../../../audit/2026-12-31-production/verdicts/amended.json).

**Cause.** At 20 turns and h = 0.2 the level 2⁺ has ω² < 0: the mesh pins the ring more strongly than the level itself is stiff. A straight line in h² through that point is not an extrapolation. The mesh error I had assigned to n = 20 is 2%, as large as the tolerance.

**What changes.** The uncharged rings with 10, 14 and 20 turns are run again at h = 0.1. G2 at x = 0 is then scored from h = 0.16, 0.125 and 0.1, for all three rings alike. The tolerance stays 0.02. If it fails again, G2 without charge is failed and stays so.

**Not blind.** From h = 0.16 and 0.125 alone I had already seen −0.003 and −0.004.

The charged rings stay at three meshes: h = 0.1 does not fit into the memory of this machine.
