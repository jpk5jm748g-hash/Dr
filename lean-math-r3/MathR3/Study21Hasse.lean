/-
Study 21, the parity bookkeeping of the Hasse invariant.

The comparison of Hasse invariants under scaling carries the exponent r-1 on one symbol and
r(r-1)/2 on the other.  For even rank the first is odd, which is why the condition does not
collapse, and the second alternates with the rank modulo four.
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

/-- The triangular exponent is even exactly when the rank is `0` or `1` modulo four. -/
theorem triangular_parity (r : ℕ) :
    Even (r * (r - 1) / 2) ↔ (r % 4 = 0 ∨ r % 4 = 1) := by
  have h : r % 4 = 0 ∨ r % 4 = 1 ∨ r % 4 = 2 ∨ r % 4 = 3 := by omega
  obtain ⟨q, hq⟩ : ∃ q, r = 4 * q + r % 4 := ⟨r / 4, by omega⟩
  rcases h with h | h | h | h <;> rw [h] at hq <;> subst hq <;>
    simp [Nat.even_iff, Nat.mul_sub, Nat.add_mul_div_left] <;> omega

end MathR3.Study21
