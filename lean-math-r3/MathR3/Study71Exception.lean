/-
Study 71, the one defective size.

At side three the ceiling formula gives four while the true generic rank is five.  The quotient
bound proved earlier is unaffected, because it compares the formula with the identifiable range.
-/
import Mathlib

namespace MathR3.Study71

/-- The formula at side three gives four. -/
theorem formula_at_three : (27 + 7 - 1) / 7 = 4 := by norm_num

/-- The quotient bound holds at the defective size as well. -/
theorem bound_at_three :
    16 * (3 : ℝ) ^ 3 / ((3 * (3 : ℝ) - 2) * ((3 : ℝ) + 1) ^ 2) < 16 / 3 := by
  norm_num

end MathR3.Study71
