/-
Study 49, the centring of the layer positions.

Measured from the centre of the stack the first moment vanishes, so the energy expansion about
the flat state carries no term linear in the curvature.
-/
import Mathlib

namespace MathR3.Study49

open Finset

/-- The first moment of the layer positions about the centre vanishes. -/
theorem first_moment (L : ℕ) :
    (∑ j ∈ range L, ((j : ℚ) - ((L : ℚ) - 1) / 2)) = 0 := by
  induction L with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have hs : (∑ j ∈ range n, ((j : ℚ) - ((n : ℚ) + 1 - 1) / 2))
        = (∑ j ∈ range n, ((j : ℚ) - ((n : ℚ) - 1) / 2)) - (n : ℚ) / 2 := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl ?_ |>.trans ?_
      · intro j _; ring
      · simp [Finset.sum_const, Finset.card_range]
        ring
    push_cast
    rw [hs, ih]
    ring
end MathR3.Study49
