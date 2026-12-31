/-
Study 13, odd perfect numbers.

The abundancy identity pins a sum of logarithms, and the largest summand is at least the
average.  Since log(q/(q−1)) decreases in q, the largest summand sits at the least prime
factor, and solving the resulting inequality bounds that factor.  This file carries out
the solving step.
-/
import Mathlib

namespace MathR3.Study13

open Real

/-- `1 < exp x` for positive `x`. -/
theorem one_lt_exp {x : ℝ} (hx : 0 < x) : 1 < Real.exp x := by
  have h := Real.exp_lt_exp.mpr hx
  rwa [Real.exp_zero] at h

/-- If `log(q/(q−1)) ≥ x` with `x > 0` and `q > 1`, then `q ≤ e^x/(e^x − 1)`. -/
theorem bound_of_log_ge {q x : ℝ} (hq : 1 < q) (hx : 0 < x)
    (h : x ≤ Real.log (q / (q - 1))) :
    q ≤ Real.exp x / (Real.exp x - 1) := by
  have hq1 : 0 < q - 1 := by linarith
  have hpos : 0 < q / (q - 1) := div_pos (by linarith) hq1
  have hexp : Real.exp x ≤ q / (q - 1) := by
    calc Real.exp x ≤ Real.exp (Real.log (q / (q - 1))) := Real.exp_le_exp.mpr h
      _ = q / (q - 1) := Real.exp_log hpos
  have hgt : 1 < Real.exp x := one_lt_exp hx
  have hden : 0 < Real.exp x - 1 := by linarith
  have hmul : Real.exp x * (q - 1) ≤ q := by
    rw [le_div_iff₀ hq1] at hexp
    linarith [hexp]
  rw [le_div_iff₀ hden]
  linarith [hmul]

/-- The same bound in the form used in the text. -/
theorem bound_alt {x : ℝ} (hx : 0 < x) :
    Real.exp x / (Real.exp x - 1) = 1 / (1 - Real.exp (-x)) := by
  have hgt : 1 < Real.exp x := one_lt_exp hx
  have h1 : Real.exp x ≠ 0 := ne_of_gt (Real.exp_pos x)
  have h2 : Real.exp x - 1 ≠ 0 := by intro hh; rw [sub_eq_zero] at hh; linarith [hh.symm]
  rw [Real.exp_neg]
  field_simp

end MathR3.Study13
