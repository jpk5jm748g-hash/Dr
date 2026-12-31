/-
Study 10, the fixed point form of the branch.

Away from the poles the branch equation is an exact fixed point equation, and the two bounds it
gives need no expansion.  Two standard facts about the arctangent are taken as hypotheses here,
because the Mathlib revision pinned for this build carries neither: that it is positive on the
positive axis, and that it is below its argument there.  What is checked below is the algebra
that turns those two facts into the two sided bound.
-/
import Mathlib

namespace MathR3.Study10

open Real

/-- The lower bound: the root lies above the pole. -/
theorem above_pole {ω c : ℝ} (hpos : 0 < arctan (4 / ω))
    (hfix : ω = c + 2 * arctan (4 / ω)) : c < ω := by
  linarith [hfix, hpos]

/-- The upper bound, before substituting the lower one. -/
theorem below_shift {ω c : ℝ} (hω : 0 < ω) (hlt : arctan (4 / ω) < 4 / ω)
    (hfix : ω = c + 2 * arctan (4 / ω)) : ω < c + 8 / ω := by
  have h : 2 * arctan (4 / ω) < 8 / ω := by
    have h2 : 2 * arctan (4 / ω) < 2 * (4 / ω) := by linarith
    calc 2 * arctan (4 / ω) < 2 * (4 / ω) := h2
      _ = 8 / ω := by ring
  linarith [hfix, h]

/-- The two bounds combined: with the pole at `c > 0`, the root lies in `(c, c + 8/c)`. -/
theorem two_sided {ω c : ℝ} (hc : 0 < c) (hω : 0 < ω)
    (hpos : 0 < arctan (4 / ω)) (hlt : arctan (4 / ω) < 4 / ω)
    (hfix : ω = c + 2 * arctan (4 / ω)) : c < ω ∧ ω < c + 8 / c := by
  have hlo := above_pole hpos hfix
  have hhi := below_shift hω hlt hfix
  refine ⟨hlo, lt_of_lt_of_le hhi ?_⟩
  have hmono : 8 / ω ≤ 8 / c := by
    apply div_le_div_of_nonneg_left (by norm_num) hc hlo.le
  linarith [hmono]

end MathR3.Study10
