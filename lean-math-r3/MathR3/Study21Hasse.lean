/-
Study 21, the parity bookkeeping of the Hasse invariant.

The comparison of Hasse invariants under scaling carries the exponent r-1 on one symbol and
the triangular number r(r-1)/2 on the other.  For even rank the first is odd, which is why
the condition does not collapse; the triangular number alternates even, even, odd, odd with
the rank modulo four, which fixes the sign in the norm condition.
-/
import Mathlib

namespace MathR3.Study21

/-- For even rank at least two, the exponent `r - 1` is odd, so that symbol survives. -/
theorem rank_sub_one_odd {r : ℕ} (hr : Even r) (h2 : 2 ≤ r) : Odd (r - 1) := by
  obtain ⟨t, ht⟩ := hr
  subst ht
  refine ⟨t - 1, ?_⟩
  omega

/-- For odd rank the exponent `r - 1` is even, which is why the odd case collapses. -/
theorem rank_sub_one_even {r : ℕ} (hr : Odd r) : Even (r - 1) := by
  obtain ⟨t, ht⟩ := hr
  subst ht
  exact ⟨t, by omega⟩

/-- The triangular number of `4q` is even. -/
theorem tri_zero (q : ℕ) : Even (2 * q * (4 * q - 1)) :=
  ⟨q * (4 * q - 1), by ring⟩

/-- The triangular number of `4q+1` is even. -/
theorem tri_one (q : ℕ) : Even (2 * q * (4 * q + 1)) :=
  ⟨q * (4 * q + 1), by ring⟩

/-- The triangular number of `4q+2` is odd. -/
theorem tri_two (q : ℕ) : Odd ((2 * q + 1) * (4 * q + 1)) :=
  Odd.mul ⟨q, by ring⟩ ⟨2 * q, by ring⟩

/-- The triangular number of `4q+3` is odd. -/
theorem tri_three (q : ℕ) : Odd ((4 * q + 3) * (2 * q + 1)) :=
  Odd.mul ⟨2 * q + 1, by ring⟩ ⟨q, by ring⟩

/-- The triangular number in each residue class, with the division cleared. -/
theorem tri_values (q : ℕ) :
    2 * (2 * q * (4 * q - 1)) = (4 * q) * (4 * q - 1) ∧
    2 * (2 * q * (4 * q + 1)) = (4 * q + 1) * (4 * q) ∧
    2 * ((2 * q + 1) * (4 * q + 1)) = (4 * q + 2) * (4 * q + 1) ∧
    2 * ((4 * q + 3) * (2 * q + 1)) = (4 * q + 3) * (4 * q + 2) := by
  refine ⟨by ring, by ring, by ring, by ring⟩

end MathR3.Study21
