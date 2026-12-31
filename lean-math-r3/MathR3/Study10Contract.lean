/-
Study 10, the fixed point map is a contraction.

Differentiating the fixed point map cancels the square of the variable and leaves a bound that
is uniform in the index: the derivative is 8/(w^2+16), which is below 0.145 once w is at least
2 pi.  The algebra of that cancellation and the resulting bound are checked here.
-/
import Mathlib

namespace MathR3.Study10

open Real

/-- The derivative of the fixed point map, with the square of the variable cancelled. -/
theorem deriv_form {ω : ℝ} (hω : 0 < ω) :
    2 * (1 / (1 + (4 / ω) ^ 2)) * (4 / ω ^ 2) = 8 / (ω ^ 2 + 16) := by
  have h1 : ω ^ 2 ≠ 0 := by positivity
  have h2 : (1 : ℝ) + (4 / ω) ^ 2 ≠ 0 := by positivity
  have h3 : ω ^ 2 + 16 ≠ 0 := by positivity
  field_simp
  ring

/-- The contraction constant: the derivative is below `0.145` once `ω ≥ 2π`.
The numeric input is `3.14 < π`; with only `3 < π` the bound `8/52 = 0.1538` is too weak. -/
theorem contraction_bound {ω : ℝ} (hπ : 3.14 < π) (hω : 2 * π ≤ ω) :
    8 / (ω ^ 2 + 16) < 0.145 := by
  have h6 : (6.28 : ℝ) < ω := by linarith
  have hsq : (39.4 : ℝ) < ω ^ 2 := by nlinarith [h6]
  have hpos : (0 : ℝ) < ω ^ 2 + 16 := by nlinarith [hsq]
  rw [div_lt_iff₀ hpos]
  nlinarith [hsq]

end MathR3.Study10
