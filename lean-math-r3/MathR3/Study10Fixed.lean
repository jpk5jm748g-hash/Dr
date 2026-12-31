/-
Study 10, the fixed point form of the branch.

Away from the poles the branch equation is an exact fixed point equation, and the two bounds it
gives need no expansion: the arctangent is positive and is below its argument.
-/
import Mathlib

namespace MathR3.Study10

open Real

/-- The lower bound: the root lies above the pole. -/
theorem above_pole {ω c : ℝ} (hω : 0 < ω) (hfix : ω = c + 2 * arctan (4 / ω)) : c < ω := by
  have h4 : 0 < 4 / ω := by positivity
  have : 0 < arctan (4 / ω) := Real.arctan_pos.mpr h4
  linarith [hfix]

/-- The upper bound, before substituting the lower one. -/
theorem below_shift {ω c : ℝ} (hω : 0 < ω) (hfix : ω = c + 2 * arctan (4 / ω)) :
    ω < c + 8 / ω := by
  have h4 : 0 < 4 / ω := by positivity
  have hlt : arctan (4 / ω) < 4 / ω := Real.arctan_lt_self h4
  have : 2 * arctan (4 / ω) < 8 / ω := by
    have : 2 * arctan (4 / ω) < 2 * (4 / ω) := by linarith
    calc 2 * arctan (4 / ω) < 2 * (4 / ω) := this
      _ = 8 / ω := by ring
  linarith [hfix]

/-- The two bounds combined: with the pole at `c > 0`, the root lies in `(c, c + 8/c)`. -/
theorem two_sided {ω c : ℝ} (hc : 0 < c) (hω : 0 < ω) (hfix : ω = c + 2 * arctan (4 / ω)) :
    c < ω ∧ ω < c + 8 / c := by
  have hlo := above_pole hω hfix
  have hhi := below_shift hω hfix
  refine ⟨hlo, lt_of_lt_of_le hhi ?_⟩
  have : 8 / ω ≤ 8 / c := by
    apply div_le_div_of_nonneg_left (by norm_num) hc hlo.le
  linarith [this]

end MathR3.Study10
