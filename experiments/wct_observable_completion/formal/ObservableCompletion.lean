/-
Algebra behind the relativistic ring, checked with Lean 4.23.0 (core library only).
What is proved here is the algebra. The steps from field theory to these formulas are in reports/01 to 03.
-/
open Lean.Grind

namespace Ring
variable {α : Type} [Field α] [IsCharP α 0]

/-- Out-of-plane and in-plane level squares, in units B/(U R^4), of a ring with inertia ratio X. -/
def out (p : α) : α := p ^ 2 * (p ^ 2 - 1)
def inn (p X : α) : α := p ^ 2 * (p ^ 2 - 1) ^ 2 / (p ^ 2 + X)

/-- Equal inertia along the axis and in the plane fixes X = 1. -/
theorem isotropy (X : α) : (1 + X) / 2 = 1 ↔ X = 1 := by
  constructor <;> intro h <;> grind

theorem ratio_in_out (p : α) (h1 : p ^ 2 + 1 ≠ 0) (h2 : p ^ 2 - 1 ≠ 0) (h3 : p ≠ 0) :
    inn p 1 / out p = (p ^ 2 - 1) / (p ^ 2 + 1) := by
  unfold inn out; grind

/-- (E(2-)/E(2+))^2 = 5/3, (E(3-)/E(2+))^2 = 8, (E(3+)/E(2+))^2 = 10. -/
theorem level_ratios : out (2 : α) / inn 2 1 = 5 / 3 ∧ inn (3 : α) 1 / inn 2 1 = 8 ∧ out (3 : α) / inn 2 1 = 10 := by
  unfold inn out; refine ⟨?_, ?_, ?_⟩ <;> grind

/-- The level energy from three masses: bending energy Eb = pi B/R, rotational constant b = 1/(M R^2), M = 2 pi R U. -/
theorem masses_only (p B U R c M Eb b : α) (hU : U ≠ 0) (hR : R ≠ 0) (hc : c ≠ 0)
    (hM : M = 2 * c * R * U) (hE : Eb = c * B / R) (hb : b = 1 / (M * R ^ 2)) :
    out p * B / (U * R ^ 4) = out p * (2 * Eb * b) := by
  subst hM hE hb; grind

/-- Second difference of the mass family M n = a n + e/n gives n^2 times it equal to 2 (e/n) n^2/(n^2-1). -/
theorem second_difference (a e n : α) (h0 : n ≠ 0) (h1 : n + 1 ≠ 0) (h2 : n - 1 ≠ 0) :
    (a * (n + 1) + e / (n + 1)) + (a * (n - 1) + e / (n - 1)) - 2 * (a * n + e / n) = 2 * e / (n * (n + 1) * (n - 1)) := by
  grind

/-- Turning ring: with rim speed v, wave speed law w = 2 v/(1+v^2)/R, J W/M = v^2/(1+v^2) and W = v/R (first-order rotation), the level is 2 W (1 - J W/M). -/
theorem turning (v R W y : α) (hv : 1 + v ^ 2 ≠ 0) (hW : W = v / R) (hy : y = v ^ 2 / (1 + v ^ 2)) :
    2 * v / (1 + v ^ 2) / R = 2 * W * (1 - y) := by
  subst hW hy; grind

/-- Pair spectra are one at zero pair mass. -/
theorem shape_two_waves : (7 : α) / 39 * ((4 * 1 - 3) ^ 2 + 6 * (1 - 1)) + 32 / 39 = 1 := by grind
theorem shape_three_waves : (5 : α) / 8 * (16 / 25) * ((1 - 9 / 4) ^ 2 + 3 / 4 * (1 - 1)) + 3 / 8 = 1 := by grind

/-- Photon box: the product of the edges does not depend on the speed (t = exp of the rapidity). -/
theorem box_edges (e t : α) (h : t ≠ 0) : (e * t) * (e / t) = e ^ 2 := by grind

/-- Static cost inside a charged medium: a square plus its least value, at x = g - M2. -/
theorem medium_kernel (x m g M2 : α) (h : x + M2 ≠ 0) :
    x + m + g ^ 2 / (x + M2) = (x + M2 - g) ^ 2 / (x + M2) + (m - M2 + 2 * g) := by grind
end Ring

namespace Vacuum
variable {R : Type} [Field R] [IsCharP R 0] [LE R] [LT R] [LinearOrder R] [OrderedRing R]
open Field.IsOrdered OrderedRing

/-- Response of a relativistic vacuum with finitely many positive-norm states (weight s, mass squared u), at momentum squared x. -/
def response : List (R × R) → R → R
  | [], _ => 0
  | q :: t, x => q.1 / (x + q.2) + response t x

theorem one_falls (s u x y : R) (hs : 0 ≤ s) (hu : 0 < u) (hx : 0 ≤ x) (hy : x ≤ y) : s / (y + u) ≤ s / (x + u) := by
  have h1 : 0 < x + u := by grind
  have h2 : 0 < y + u := by grind
  have h4 : 0 ≤ (x + u)⁻¹ := Preorder.le_of_lt (inv_pos_iff.mpr h1)
  have h5 : 0 ≤ (y + u)⁻¹ := Preorder.le_of_lt (inv_pos_iff.mpr h2)
  have h7 : 0 ≤ y - x := by grind
  have h6 : 0 ≤ s * (y - x) * ((x + u)⁻¹ * (y + u)⁻¹) := mul_nonneg (mul_nonneg hs h7) (mul_nonneg h4 h5)
  have n1 : x + u ≠ 0 := by grind
  have n2 : y + u ≠ 0 := by grind
  have h3 : s / (x + u) - s / (y + u) = s * (y - x) * ((x + u)⁻¹ * (y + u)⁻¹) := by
    clear h1 h2 h4 h5 h6 h7 hs hu hx hy
    grind
  grind

/-- The response never rises with momentum. -/
theorem falls : (states : List (R × R)) → (∀ q ∈ states, 0 ≤ q.1 ∧ 0 < q.2) → (x y : R) → 0 ≤ x → x ≤ y → response states y ≤ response states x
  | [], _, _, _, _, _ => by simp [response]; exact Preorder.le_refl 0
  | q :: t, h, x, y, hx, hy => by
    have a := one_falls q.1 q.2 x y (h q (by simp)).1 (h q (by simp)).2 hx hy
    have b := falls t (fun r hr => h r (by simp [hr])) x y hx hy
    simp only [response]
    grind

/-- The WCT kernel a x^2 - 2 x + m, a = 1 + A, in x = k^2. -/
def kernel (a m x : R) : R := a * x ^ 2 - 2 * x + m

omit [LE R] [LT R] [LinearOrder R] [OrderedRing R] in
theorem kernel_dip (a m : R) (ha : a ≠ 0) : kernel a m (1 / a) = m - 1 / a := by
  unfold kernel; grind

/-- No list of positive-norm states has the response 1/kernel at both x = 0 and x = 1/a, for any stable case (kernel positive everywhere). -/
theorem no_vacuum (a m : R) (ha : 0 < a) (hm : 1 / a < m) (states : List (R × R)) (h : ∀ q ∈ states, 0 ≤ q.1 ∧ 0 < q.2) :
    ¬ (response states 0 = 1 / kernel a m 0 ∧ response states (1 / a) = 1 / kernel a m (1 / a)) := by
  intro ⟨e0, e1⟩
  have na : a ≠ 0 := by grind
  have pa : 0 < 1 / a := by
    have := inv_pos_iff.mpr ha
    grind
  have f := falls states h 0 (1 / a) (Preorder.le_refl 0) (Preorder.le_of_lt pa)
  have k0 : kernel a m 0 = m := by unfold kernel; grind
  rw [e0, e1, k0, kernel_dip a m na] at f
  have p1 : 0 < m := by grind
  have p2 : 0 < m - 1 / a := by grind
  have pos : 0 < (1 / a) * ((m - 1 / a)⁻¹ * m⁻¹) := mul_pos pa (mul_pos (inv_pos_iff.mpr p2) (inv_pos_iff.mpr p1))
  have n1 : m ≠ 0 := by grind
  have n2 : m - 1 / a ≠ 0 := by grind
  generalize 1 / a = z at *
  have d : 1 / (m - z) - 1 / m = z * ((m - z)⁻¹ * m⁻¹) := by
    clear f pos p1 p2 pa hm
    grind
  grind
end Vacuum

namespace Virial
variable {R : Type} [Field R] [IsCharP R 0] [LE R] [LT R] [LinearOrder R] [OrderedRing R]

/-- Energies per length of a static line: D transverse gradients, V potential, W winding, B longitudinal field (and any term of inverse-square scaling),
F field transverse to the line, S the part of a Skyrme term that grows with the winding. Balance across the line: V + W = B.
Then the tension D + V + B - W - F - S equals D + 2 V - F - S. -/
theorem tension (D V W B F S T : R) (balance : V + W = B) (hT : T = D + V + B - W - F - S) : T = D + 2 * V - F - S := by grind

/-- Without F and S a line of zero tension is empty. -/
theorem trivial_without_field (D V W B T : R) (hD : 0 ≤ D) (hV : 0 ≤ V) (balance : V + W = B) (hT : T = D + V + B - W) (h0 : T = 0) : D = 0 ∧ V = 0 := by
  constructor <;> grind
end Virial

#print axioms Ring.level_ratios
#print axioms Ring.masses_only
#print axioms Ring.turning
#print axioms Ring.medium_kernel
#print axioms Vacuum.falls
#print axioms Vacuum.no_vacuum
#print axioms Virial.trivial_without_field
