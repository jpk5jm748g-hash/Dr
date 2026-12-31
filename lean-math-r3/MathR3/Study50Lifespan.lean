/-
Study 50, the life span under suction.

The area falls at the constant rate of the suction, so a classical solution cannot persist past
the time at which the area would reach zero.
-/
import Mathlib

namespace MathR3.Study50

/-- A nonnegative area falling linearly bounds the life span. -/
theorem lifespan {A₀ Q t : ℝ} (hQ : 0 < Q) (harea : 0 ≤ A₀ - Q * t) : t ≤ A₀ / Q := by
  rw [le_div_iff₀ hQ]
  nlinarith [harea]

end MathR3.Study50
