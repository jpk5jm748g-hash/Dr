/-
Study 10, simplicity of the branch.

The derivative of the branch function is a sum of a secant square and a positive term, so it
never drops to one half.  Every root is therefore simple, and a uniform perturbation moves a
root by at most twice its size.
-/
import Mathlib

namespace MathR3.Study10

open Real

/-- The derivative of the branch function exceeds one half wherever it is defined. -/
theorem deriv_gt {ω : ℝ} (hω : ω ≠ 0) (hc : cos (ω / 2) ≠ 0) :
    1 / 2 < 1 / (2 * cos (ω / 2) ^ 2) + 4 / ω ^ 2 := by
  have hcs : 0 < cos (ω / 2) ^ 2 := by positivity
  have hle : cos (ω / 2) ^ 2 ≤ 1 := by
    have := Real.neg_one_le_cos (ω / 2)
    have h2 := Real.cos_le_one (ω / 2)
    nlinarith [this, h2]
  have h1 : 1 / 2 ≤ 1 / (2 * cos (ω / 2) ^ 2) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    nlinarith [hle, hcs]
  have h2 : 0 < 4 / ω ^ 2 := by positivity
  linarith

end MathR3.Study10
