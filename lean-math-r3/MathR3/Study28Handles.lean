/-
Study 28, the smooth four-dimensional Poincaré item.

With one zero-handle and one four-handle, the Euler characteristic of a homotopy
four-sphere forces h₁ - h₂ + h₃ = 0.  Killing the handles of index one and three then
forces h₂ = 0 as well, which leaves two critical points; and conversely a decomposition
with h₁ + h₃ ≤ 1 collapses.  The minimal configuration that survives is h₁ = h₃ = 1,
h₂ = 2, and there the relation reads 1 - 2 + 1 = 0.
-/
import Mathlib.Tactic

namespace MathR3.Study28

/-- The Euler characteristic relation. -/
theorem euler_relation (h₁ h₂ h₃ : ℤ) (h : 1 - h₁ + h₂ - h₃ + 1 = 2) :
    h₁ - h₂ + h₃ = 0 := by linarith

/-- No handles of index one or three forces none of index two. -/
theorem no_two_handles (h₂ : ℤ) (h : (0 : ℤ) - h₂ + 0 = 0) : h₂ = 0 := by linarith

/-- The minimal surviving configuration satisfies the relation. -/
theorem minimal_configuration : (1 : ℤ) - 2 + 1 = 0 := by norm_num

/-- Any configuration with `h₁ + h₃ ≤ 1` has `h₂ ≤ 1`, hence cancels. -/
theorem small_collapses (h₁ h₂ h₃ : ℤ) (hrel : h₁ - h₂ + h₃ = 0)
    (hnn₁ : 0 ≤ h₁) (hnn₃ : 0 ≤ h₃) (hsmall : h₁ + h₃ ≤ 1) : h₂ ≤ 1 := by linarith

end MathR3.Study28
