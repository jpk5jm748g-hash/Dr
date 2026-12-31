/-
Study 6, duodecimal arithmetic.

Both advantages exceed one, so every weighting of them does.  That is what makes the
workload inequality independent of the weighting.
-/
import Mathlib

namespace MathR3.Study06

open Real

/-- A weighted mean of two numbers above one is above one. -/
theorem weighted_mean_gt_one {a b w₁ w₂ : ℝ} (ha : 1 < a) (hb : 1 < b)
    (h₁ : 0 ≤ w₁) (h₂ : 0 ≤ w₂) (hpos : 0 < w₁ + w₂) :
    1 < (w₁ * a + w₂ * b) / (w₁ + w₂) := by
  rw [lt_div_iff hpos, one_mul]
  have e₁ : w₁ * 1 ≤ w₁ * a := mul_le_mul_of_nonneg_left ha.le h₁
  have e₂ : w₂ * 1 ≤ w₂ * b := mul_le_mul_of_nonneg_left hb.le h₂
  rcases lt_or_eq_of_le h₁ with hw₁ | hw₁
  · have : w₁ * 1 < w₁ * a := by
      exact (mul_lt_mul_left hw₁).mpr ha
    linarith
  · have hw₂ : 0 < w₂ := by linarith [hpos, hw₁]
    have : w₂ * 1 < w₂ * b := (mul_lt_mul_left hw₂).mpr hb
    linarith

/-- The density advantage exceeds one. -/
theorem density_margin : 1 < Real.log 5 / Real.log 3 := by
  have h3 : (0 : ℝ) < Real.log 3 := Real.log_pos (by norm_num)
  rw [lt_div_iff h3, one_mul]
  exact Real.log_lt_log (by norm_num) (by norm_num)

/-- The worst-case length advantage exceeds one. -/
theorem length_margin : 1 < Real.log 3 / Real.log 2 := by
  have h2 : (0 : ℝ) < Real.log 2 := Real.log_pos (by norm_num)
  rw [lt_div_iff h2, one_mul]
  exact Real.log_lt_log (by norm_num) (by norm_num)

/-- Their product telescopes, which is the combined margin recorded in the text. -/
theorem product_telescopes :
    (Real.log 5 / Real.log 3) * (Real.log 3 / Real.log 2) = Real.log 5 / Real.log 2 := by
  have h3 : Real.log 3 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))
  field_simp

end MathR3.Study06
