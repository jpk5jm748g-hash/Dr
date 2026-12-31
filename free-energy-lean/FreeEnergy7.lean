import Mathlib
open Real
namespace FreeEnergy

/-- J.125 (a): Schwarz bound, kappa >= 1. -/
theorem strength_lower {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h1 : ∑ i ∈ s, w i = 1) : (∑ i ∈ s, w i * x i) ^ 2 ≤ ∑ i ∈ s, w i * x i ^ 2 := by
  have h : 0 ≤ ∑ i ∈ s, w i * (x i - ∑ j ∈ s, w j * x j) ^ 2 :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  set m := ∑ j ∈ s, w j * x j with hm
  have e : ∑ i ∈ s, w i * (x i - m) ^ 2 = ∑ i ∈ s, w i * x i ^ 2 - m ^ 2 := by
    have : ∀ i ∈ s, w i * (x i - m) ^ 2 = w i * x i ^ 2 - 2 * m * (w i * x i) + m ^ 2 * w i :=
      fun i _ => by ring
    rw [Finset.sum_congr rfl this, Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, h1, ← hm]; ring
  linarith

/-- J.125 (a): the Kantorovich step for the mean m and the mean square v. -/
theorem strength_upper (a b m v : ℝ) (hab : 0 < a * b) (h : v ≤ (a + b) * m - a * b) :
    4 * (a * b) * v ≤ (a + b) ^ 2 * m ^ 2 := by
  nlinarith [sq_nonneg ((a + b) * m - 2 * (a * b)), mul_le_mul_of_nonneg_left h hab.le]

/-- J.125 (a): the mean square of values between a and b. -/
theorem strength_mean {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (a b : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h1 : ∑ i ∈ s, w i = 1) (hx : ∀ i ∈ s, a ≤ x i ∧ x i ≤ b) :
    ∑ i ∈ s, w i * x i ^ 2 ≤ (a + b) * (∑ i ∈ s, w i * x i) - a * b := by
  have h : 0 ≤ ∑ i ∈ s, w i * ((x i - a) * (b - x i)) :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi)
      (mul_nonneg (by linarith [(hx i hi).1]) (by linarith [(hx i hi).2]))
  have e : ∑ i ∈ s, w i * ((x i - a) * (b - x i)) =
      (a + b) * (∑ i ∈ s, w i * x i) - a * b - ∑ i ∈ s, w i * x i ^ 2 := by
    have : ∀ i ∈ s, w i * ((x i - a) * (b - x i)) =
        (a + b) * (w i * x i) - a * b * w i - w i * x i ^ 2 := fun i _ => by ring
    rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, h1, mul_one]
  linarith

/-- J.125 (b): one level gives the charge itself. -/
theorem one_level (q d : ℝ) (hd : d ≠ 0) : q * (1 / d ^ 2) / (1 / d) ^ 2 = q := by
  field_simp

/-- J.125, Step 1: derivative of the inverse response of one level. -/
theorem level_shift (q d Y : ℝ) (h : d + q * Y ≠ 0) :
    HasDerivAt (fun y => ((d + q * y)⁻¹)⁻¹) q Y := by
  have : (fun y => ((d + q * y)⁻¹)⁻¹) = fun y => d + q * y := by funext y; exact inv_inv _
  rw [this]
  simpa using ((hasDerivAt_id Y).const_mul q).const_add d

/-- J.126 (b): the lowering by the mode and the direct term cancel. -/
theorem circuit_cancels (Q q C : ℝ) (hC : 0 < C) :
    0 ≤ (Q - q) ^ 2 / (2 * C) ∧ (q - q) ^ 2 / (2 * C) = 0 ∧
      -(q * q / C) + q ^ 2 / (2 * C) + q ^ 2 / (2 * C) = 0 := by
  refine ⟨by positivity, by simp, by field_simp; ring⟩

/-- J.127 (a): the gap stays open below twice the rest energy. -/
theorem gap_stays (m U l f : ℝ) (hU : U < 2 * m) (hl : m ≤ |l|) (hf : |f - l| ≤ U / 2) :
    0 < |f| := by
  have : |l| ≤ |f| + |f - l| := by
    have := abs_sub_abs_le_abs_sub l f
    rw [abs_sub_comm l f] at this; linarith
  linarith

/-- J.127: the reference pickup and the winding of J.115 are below the least potential. -/
theorem below_threshold : (2 * 0.0699 : ℝ) < 1.022e6 ∧ (2 * 385.3 : ℝ) < 1.022e6 := by norm_num

end FreeEnergy
