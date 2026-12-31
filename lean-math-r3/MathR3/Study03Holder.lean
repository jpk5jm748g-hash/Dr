/-
Study 03, the Holder exponent of a dimension-lowering map.

The dimension bound rearranges into a bound on the exponent, and the two forms are equivalent.
-/
import Mathlib

namespace MathR3.Study03

/-- The dimension inequality and the exponent inequality are the same statement. -/
theorem exponent_iff {m n α : ℝ} (hα : 0 < α) (hn : 0 < n) :
    (n : ℝ) ≤ m / α ↔ α ≤ m / n := by
  rw [le_div_iff₀ hα, le_div_iff₀ hn]
  constructor <;> intro h <;> nlinarith [h]

end MathR3.Study03
