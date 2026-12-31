/-
Study 28, the handle count.

Euler characteristic two forces the number of two handles to equal the sum of the numbers of
one and three handles; with no one handles the two middle counts agree, which is what makes
the incidence matrix square.
-/
import Mathlib

namespace MathR3.Study28

/-- Euler characteristic two, with the top and bottom handle, forces `h₂ = h₁ + h₃`. -/
theorem middle_count (h₁ h₂ h₃ : ℤ) (hχ : 1 - h₁ + h₂ - h₃ + 1 = 2) : h₂ = h₁ + h₃ := by
  linarith

/-- With no one handles the two middle counts agree, so the incidence matrix is square. -/
theorem square_matrix (h₂ h₃ : ℤ) (hχ : 1 - 0 + h₂ - h₃ + 1 = 2) : h₂ = h₃ := by
  linarith

/-- The first decomposition that is not already two balls glued along their boundary. -/
theorem first_nontrivial (h₂ h₃ : ℕ) (heq : h₂ = h₃) (hle : h₂ ≤ 1) (hne : h₂ ≠ 0) :
    h₂ = 1 ∧ h₃ = 1 := by
  omega

end MathR3.Study28
