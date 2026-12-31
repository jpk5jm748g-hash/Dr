/-
Study 20, the parity of the analytic rank.

Parity removes the odd values: an even algebraic rank and an even analytic rank leave only the
even possibilities, and four is one of them.
-/
import Mathlib

namespace MathR3.Study20

/-- A root number of `+1` pairs with an even order of vanishing. -/
theorem even_order {r : ℕ} (h : (-1 : ℤ) ^ r = 1) : Even r := by
  by_contra hodd
  rw [Nat.not_even_iff_odd] at hodd
  rw [hodd.neg_one_pow] at h
  norm_num at h

/-- Four is even, so the recorded algebraic rank is consistent with the parity. -/
theorem four_even : Even 4 := by decide

end MathR3.Study20
