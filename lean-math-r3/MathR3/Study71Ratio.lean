/-
Study 71, geometric information encoding.

The identifiable range reaches (n+1)²/16 and the generic rank is about n³/(3n−2), so the
open interval of ranks is a bounded factor rather than a growing one.  The bound is 16/3,
and it follows from one polynomial inequality.
-/
import Mathlib

namespace MathR3.Study71

/-- The quotient of the two endpoints is below `16/3` for every positive `n`. -/
theorem ratio_lt (n : ℕ) (hn : 1 ≤ n) :
    16 * (n : ℝ) ^ 3 / ((3 * (n : ℝ) - 2) * ((n : ℝ) + 1) ^ 2) < 16 / 3 := by
  have hn1 : (1 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  have h3 : (0 : ℝ) < 3 * (n : ℝ) - 2 := by linarith
  have hsq : (0 : ℝ) < ((n : ℝ) + 1) ^ 2 := by positivity
  have hden : (0 : ℝ) < (3 * (n : ℝ) - 2) * ((n : ℝ) + 1) ^ 2 := mul_pos h3 hsq
  rw [div_lt_div_iff₀ hden (by norm_num : (0 : ℝ) < 3)]
  nlinarith [hn1, sq_nonneg ((n : ℝ) - 1), sq_nonneg (n : ℝ)]

/-- The polynomial inequality behind it. -/
theorem key_inequality (x : ℝ) (hx : 1 ≤ x) : 3 * x ^ 3 < (3 * x - 2) * (x + 1) ^ 2 := by
  nlinarith [hx, sq_nonneg (x - 1), sq_nonneg x]

end MathR3.Study71
