/-
Study 21, the splitting criterion.

At an odd prime away from the discriminant the Hilbert symbol reduces to a Legendre symbol
raised to the valuation of the ratio.  A symbol with values in plus and minus one raised to an
even exponent is one, which is why only the odd valuations constrain the ratio.
-/
import Mathlib

namespace MathR3.Study21

/-- A sign raised to an even exponent is one, so even valuations impose no condition. -/
theorem even_valuation_free {x : ℤ} (hx : x = 1 ∨ x = -1) {v : ℕ} (hv : Even v) :
    x ^ v = 1 := by
  obtain ⟨t, ht⟩ := hv
  subst ht
  rcases hx with h | h <;> subst h
  · simp
  · rw [show t + t = 2 * t by ring, pow_mul]
    norm_num

/-- An odd valuation leaves the symbol itself, so the prime must split. -/
theorem odd_valuation_forces {x : ℤ} (hx : x = 1 ∨ x = -1) {v : ℕ} (hv : Odd v) :
    x ^ v = x := by
  obtain ⟨t, ht⟩ := hv
  subst ht
  rcases hx with h | h <;> subst h
  · simp
  · rw [pow_succ, pow_mul]
    norm_num

end MathR3.Study21
