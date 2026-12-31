/-
Algebra behind the production and electromagnetic closure study, checked with Lean 4.23.0 (core library only).
What is proved here is the algebra. The steps from field theory to these statements are in reports/01 to 03.
-/
open Lean.Grind
set_option linter.unusedSectionVars false

namespace Levels
variable {α : Type} [Field α] [IsCharP α 0]

/-- Levels squared at bending stiffness u and self-field strength v: a u + b v. Two levels fix u and v; every further level is then a prediction. -/
def E2m (u v : α) : α := 12 * u + 20 / 3 * v
def E2p (u v : α) : α := 36 / 5 * u + 28 / 5 * v
def E3p (u v : α) : α := 72 * u + 104 / 5 * v
def E3m (u v : α) : α := 288 / 5 * u + 96 / 5 * v
def E4m (u v : α) : α := 240 * u + 4528 / 105 * v
def E4p (u v : α) : α := 3600 / 17 * u + 3504 / 85 * v
def E5p (u v : α) : α := 600 * u + 23368 / 315 * v
def E5m (u v : α) : α := 7200 / 13 * u + 6560 / 91 * v

theorem rule_3p (u v : α) : 5 * E3p u v = 66 * E2m u v - 60 * E2p u v := by unfold E3p E2m E2p; grind
theorem rule_3m (u v : α) : 5 * E3m u v = 48 * E2m u v - 40 * E2p u v := by unfold E3m E2m E2p; grind
theorem rule_4m (u v : α) : E4m u v = 1884 / 35 * E2m u v - 1184 / 21 * E2p u v := by unfold E4m E2m E2p; grind
theorem rule_4p (u v : α) : E4p u v = 3936 / 85 * E2m u v - 812 / 17 * E2p u v := by unfold E4p E2m E2p; grind
theorem rule_5p (u v : α) : E5p u v = 15454 / 105 * E2m u v - 10204 / 63 * E2p u v := by unfold E5p E2m E2p; grind
theorem rule_5m (u v : α) : E5m u v = 12240 / 91 * E2m u v - 13400 / 91 * E2p u v := by unfold E5m E2m E2p; grind

/-- The two lowest levels determine u and v, so the rules use up all the freedom there is. -/
theorem two_levels_fix_both (u v u' v' : α) (h1 : E2m u v = E2m u' v') (h2 : E2p u v = E2p u' v') : u = u' ∧ v = v' := by
  unfold E2m at h1; unfold E2p at h2; constructor <;> grind

/-- The self-field costs nothing when the ring is merely moved (p = 1, where S = 1), in the plane or along the axis. -/
def G (p S : α) : α := (2 * p ^ 2 - 1 / 2) * S - p ^ 2 / 2 - 1
def F (p S : α) : α := (2 * p ^ 2 - 3 / 2) * S - p ^ 2 / 2
theorem shift_is_free : G (1 : α) 1 = 0 ∧ F (1 : α) 1 = 0 := by unfold G F; constructor <;> grind

/-- Form factors that multiply a whole current drop out of ratios between channels of that current. -/
theorem ratio_blind (k s a b : α) (h : 1 + k * s ≠ 0) (hb : b ≠ 0) : ((1 + k * s) * a) / ((1 + k * s) * b) = a / b := by grind

/-- One symmetric contact term gives the one-photon amplitude any value whatever, at the one momentum squared s where the pair is made. -/
theorem amplitude_is_free (s a target : α) (hs : s ≠ 0) (ha : a ≠ 0) : ∃ k : α, (1 + k * s) * a = target := by
  refine ⟨(target / a - 1) / s, ?_⟩; grind
end Levels

namespace Bounds
variable {R : Type} [Field R] [IsCharP R 0] [LE R] [LT R] [LinearOrder R] [OrderedRing R]
open Field.IsOrdered OrderedRing

theorem sq (x : R) : 0 ≤ x * x := by
  have h := OrderedRing.sq_nonneg (a := x)
  grind

/-- Kinetic and area terms against the volume element: k^2 = 1 - w, r^2 = s. -/
theorem stretch (k r a b c : R) :
    6 * (k * r) * (a * b * c) ≤ k ^ 2 * (a ^ 2 + b ^ 2 + c ^ 2) + r ^ 2 * (a ^ 2 * b ^ 2 + b ^ 2 * c ^ 2 + a ^ 2 * c ^ 2) := by
  have h1 := sq (k * a - r * b * c)
  have h2 := sq (k * b - r * a * c)
  have h3 := sq (k * c - r * a * b)
  grind

/-- Magnetic energy and the wave's share of the kinetic term against |B||D sigma|, both sides doubled: t^2 = 2 w. -/
theorem field_term (t w B S : R) (h : t ^ 2 = 2 * w) : 2 * t * (B * S) ≤ B ^ 2 + 2 * w * S ^ 2 := by
  rw [← h]
  have h1 := sq (B - t * S)
  grind

/-- Twice the energy density is above beta times twice the two pieces of the ring number. S is the wave's gradient, already part of the stretches. -/
theorem density (k r a b c t w B S beta : R) (hk : k ^ 2 = 1 - w) (ht : t ^ 2 = 2 * w) (h1 : 6 * (k * r) = beta) (h2 : 2 * t = beta)
    (hS : S ^ 2 ≤ a ^ 2 + b ^ 2 + c ^ 2) (hw : 0 ≤ w) :
    beta * (2 * (a * b * c) + B * S) ≤ 2 * (a ^ 2 + b ^ 2 + c ^ 2) + 2 * (r ^ 2 * (a ^ 2 * b ^ 2 + b ^ 2 * c ^ 2 + a ^ 2 * c ^ 2)) + B ^ 2 := by
  have e1 := stretch k r a b c
  have e2 := field_term t w B S ht
  rw [h1, hk] at e1
  rw [h2] at e2
  have e3 : 0 ≤ w * (a ^ 2 + b ^ 2 + c ^ 2 - S ^ 2) := mul_nonneg hw (by grind)
  clear hk ht h1 h2 hS hw
  grind

/-- One vector at a time: if the form A + p B + p^2 C is not negative at p0 and B + 2 p0 C is not negative, it is not negative for any p from p0 on. -/
theorem higher_sectors (A B C p0 p : R) (hC : 0 ≤ C) (hB : 0 ≤ B + 2 * p0 * C) (h0 : 0 ≤ A + p0 * B + p0 ^ 2 * C) (hp : p0 ≤ p) :
    0 ≤ A + p * B + p ^ 2 * C := by
  have d : 0 ≤ p - p0 := by grind
  have h1 := mul_nonneg d hB
  have h2 := mul_nonneg (mul_nonneg d d) hC
  grind

/-- A pair of rings costs at least 2 c n m0 when M >= c n m and m >= m0. -/
theorem pair_threshold (M c n m m0 : R) (hc : 0 ≤ c) (hn : 0 ≤ n) (h : c * n * m ≤ M) (hm : m0 ≤ m) : 2 * (c * n * m0) ≤ 2 * M := by
  have h1 : 0 ≤ c * n * (m - m0) := mul_nonneg (mul_nonneg hc hn) (by grind)
  grind
end Bounds

namespace Number
/-- Ring number is conserved and the vacuum has none: two rings made from it carry opposite numbers, and one ring alone has none. -/
theorem opposite (a b : Int) (h : a + b = 0) : b = -a := by omega
theorem no_single (a : Int) (h : a = 0) : ¬ 1 ≤ a := by omega
end Number

#print axioms Levels.rule_3p
#print axioms Levels.rule_3m
#print axioms Levels.rule_4m
#print axioms Levels.rule_4p
#print axioms Levels.rule_5p
#print axioms Levels.rule_5m
#print axioms Levels.two_levels_fix_both
#print axioms Levels.shift_is_free
#print axioms Levels.ratio_blind
#print axioms Levels.amplitude_is_free
#print axioms Bounds.stretch
#print axioms Bounds.field_term
#print axioms Bounds.density
#print axioms Bounds.higher_sectors
#print axioms Bounds.pair_threshold
#print axioms Number.opposite
#print axioms Number.no_single
