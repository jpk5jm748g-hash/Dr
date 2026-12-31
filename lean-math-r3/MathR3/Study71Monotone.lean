/-
Study 71, the quotient dips once.

The difference from the limit is a ratio of a quadratic to a cubic, positive throughout, and the
first two values show that the approach is not monotone from the start.
-/
import Mathlib

namespace MathR3.Study71

/-- The algebraic identity for the difference from the limit. -/
theorem difference_identity (n : ℝ) (h2 : 3 * n - 2 ≠ 0) (h1 : n + 1 ≠ 0) :
    16 / 3 - 16 * n ^ 3 / ((3 * n - 2) * (n + 1) ^ 2)
      = 16 * (4 * n ^ 2 - n - 2) / (3 * ((3 * n - 2) * (n + 1) ^ 2)) := by
  field_simp
  ring

/-- The first two values: the quotient dips before it climbs. -/
theorem dips_at_two :
    16 * (1 : ℚ) ^ 3 / ((3 * 1 - 2) * (1 + 1) ^ 2) = 4 ∧
    16 * (2 : ℚ) ^ 3 / ((3 * 2 - 2) * (2 + 1) ^ 2) = 32 / 9 := by
  norm_num

/-- So the second value is strictly below the first. -/
theorem not_monotone :
    16 * (2 : ℚ) ^ 3 / ((3 * 2 - 2) * (2 + 1) ^ 2)
      < 16 * (1 : ℚ) ^ 3 / ((3 * 1 - 2) * (1 + 1) ^ 2) := by
  norm_num

end MathR3.Study71
