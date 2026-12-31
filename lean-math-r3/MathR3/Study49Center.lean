/-
Study 49, the centring of the layer positions.

The first moment of the layer positions about the centre vanishes.  Equivalently, twice the sum
of the positions equals the number of layers times the last position, which is the form proved
here because it needs no division.  So the energy expansion about the flat state carries no term
linear in the curvature.
-/
import Mathlib

namespace MathR3.Study49

open Finset

/-- Twice the sum of the layer positions is the layer count times the last position; this is
the vanishing of the first moment about the centre `(L-1)/2`, cleared of its division. -/
theorem first_moment_cleared (L : ℕ) :
    2 * (∑ j ∈ range L, (j : ℚ)) = (L : ℚ) * ((L : ℚ) - 1) := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    push_cast
    push_cast at ih
    linarith [ih]

/-- The same statement over the integers, where the centre is `L - 1` doubled. -/
theorem first_moment_int (L : ℕ) :
    2 * (∑ j ∈ range L, (j : ℤ)) = (L : ℤ) * ((L : ℤ) - 1) := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    push_cast
    push_cast at ih
    linarith [ih]

end MathR3.Study49
