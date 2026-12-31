/-
Study 21, the Hodge item.

The determinant identity gives λ^r = (det φ)², so λ^r is a square.  For odd r this forces
λ to be a square and the square-ratio lemma applies, which is why every odd rank closes.
The step fails for even r, and the failure is already visible at r = 4.
-/
import Mathlib

namespace MathR3.Study21

/-- For odd `r`, evenness of `r * v` forces evenness of `v`. -/
theorem even_of_odd_mul {r v : ℕ} (hr : Odd r) (h : Even (r * v)) : Even v := by
  rcases Nat.even_or_odd v with hv | hv
  · exact hv
  · exfalso
    have : Odd (r * v) := hr.mul hv
    rw [Nat.odd_iff] at this
    rw [Nat.even_iff] at h
    omega

/-- Applied to every prime exponent at once, which is how the step is used. -/
theorem all_even {r : ℕ} (hr : Odd r) (v : ℕ → ℕ) (h : ∀ p, Even (r * v p)) :
    ∀ p, Even (v p) := fun p => even_of_odd_mul hr (h p)

/-- At the first even rank the implication fails: `4 * 1` is even while `1` is not. -/
theorem fails_at_four : Even (4 * 1) ∧ ¬ Even (1 : ℕ) := by
  constructor
  · decide
  · decide

end MathR3.Study21
