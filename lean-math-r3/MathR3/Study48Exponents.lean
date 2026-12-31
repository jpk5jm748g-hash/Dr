/-
Study 48, the two scaling exponents.

One invariance fixes the sum of the exponents and one stationary measure fixes the roughness
exponent, so neither is free.
-/
import Mathlib

namespace MathR3.Study48

/-- The scaling relation together with the roughness exponent gives the dynamic exponent. -/
theorem dynamic_exponent {χ z : ℝ} (hsum : χ + z = 2) (hrough : χ = 1 / 2) : z = 3 / 2 := by
  rw [hrough] at hsum; linarith

/-- Conversely the dynamic exponent determines the roughness exponent. -/
theorem roughness_exponent {χ z : ℝ} (hsum : χ + z = 2) (hdyn : z = 3 / 2) : χ = 1 / 2 := by
  rw [hdyn] at hsum; linarith

end MathR3.Study48
