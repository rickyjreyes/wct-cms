# 7. Handoffs to the other repositories

What each open study can take from here, and what it should not. Nothing below asks for a change there; nothing was changed there.

## wct-geometry, PR 63 (binding thresholds and compactness)

**Take**

- Two inequalities for maps to S³ with one gauged angle: E ≥ 12π²√(2s/(9s+2))·|n| ([Theorem 1](01_production.md)) and the pointwise step in Lean (`Bounds.density`). They need no symmetry and no thin-ring limit.
- The change of sign of the bending stiffness at s ≈ 0.18 to 0.205 ([section 3.3](03_stability.md)).
- F_p, G_p and k_p for every p: the magnetic self-energy of a circle to second order, at fixed length ([section 2.1](02_electromagnetic.md)).

**Do not take**

- No absolute length follows. F is free here as well.
- The minimum over all shapes is open. Theorem 1 is a lower bound, not attained.

**Open question for geometry:** existence of a minimiser for given n in the continuum, with the abelian gauge field and the potential m₂|σ|².

## LHC, PR 17 (relativistic completion)

**Take**

- The two studies agree that the vacuum kernel cannot be relativistic with positive energy, and that one photon does not make a pair of ground-state rings.
- Cross-sections of the charged quantum with the official normalisation (factor 1.02, not 1.2) and the range where they mean anything: E_U ≳ 4m ([sections 1.6 and 1.7](01_production.md)).
- Theorem 3: no pair rate of rings can be handed over. A search needs its own assumption about that rate and must label it as one.
- The identification procedure of [Amendment 5](PROTOCOL_G_AMENDMENT_5.md).

**Do not take**

- 4.8σ or 5.3σ for two rings, 72 soft pairs, 300 photons per level: withdrawn.
- Unitarity ceilings as if they were expected rates.
- 3.55 n m as a theorem.

## Mass study, PR 34 (private repository)

Only this can be said in public: nothing of its content was used or is repeated here.

**From here to there:** all masses in this study are multiples of one free scale F, and the ring mass per turn is bounded below in units of F/g. No absolute mass follows. A result there that fixes F would turn every number of [report 4](04_sensitivity.md) into GeV; it would not fix the charge of σ or the pair rate.

## This repository, PR 20

It stays the base of this work. No result of it is changed. The reserved CMS files (15 of Run2016G, 14 of Run2016H) stay unopened.
