/-
Study 64, the exponent of the sample size.

The exponent saturates at one: the two settled information exponents both cost a linear number
of samples, and the first exponent that is not linear is the third.
-/
import Mathlib

namespace MathR3.Study64

/-- The exponent is one for the two settled cases and two for the first unsettled one. -/
theorem exponent_values :
    max (1 - 1) 1 = 1 ∧ max (2 - 1) 1 = 1 ∧ max (3 - 1) 1 = 2 ∧ max (4 - 1) 1 = 3 := by
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num⟩

/-- Beyond the second exponent the saturation is inactive. -/
theorem saturation_inactive {k : ℕ} (hk : 3 ≤ k) : max (k - 1) 1 = k - 1 := by
  omega

end MathR3.Study64
