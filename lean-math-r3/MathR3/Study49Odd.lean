/-
Study 49, the odd moments.

The layer positions are symmetric about the centre, so reflecting the index negates each term and
every odd moment vanishes.  The reflection is the range reflection of the index set.
-/
import Mathlib

namespace MathR3.Study49

open Finset

/-- Reflecting the index negates the centred position. -/
theorem reflect_neg (L j : ℕ) (hj : j < L) :
    ((L - 1 - j : ℕ) : ℚ) - ((L : ℚ) - 1) / 2 = -(((j : ℚ)) - ((L : ℚ) - 1) / 2) := by
  have h : ((L - 1 - j : ℕ) : ℚ) = (L : ℚ) - 1 - (j : ℚ) := by
    have h1 : 1 ≤ L := by omega
    push_cast [Nat.cast_sub (by omega : j ≤ L - 1), Nat.cast_sub h1]
    ring
  rw [h]; ring

/-- The sum of the centred positions is its own negative, hence zero. -/
theorem sum_eq_neg_sum (L : ℕ) :
    (∑ j ∈ range L, ((j : ℚ) - ((L : ℚ) - 1) / 2))
      = -(∑ j ∈ range L, ((j : ℚ) - ((L : ℚ) - 1) / 2)) := by
  conv_lhs => rw [← Finset.sum_range_reflect]
  rw [← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl ?_
  intro j hj
  have hj' : j < L := Finset.mem_range.mp hj
  have : L - 1 - j = L - 1 - j := rfl
  simpa using reflect_neg L j hj'

end MathR3.Study49
