/-
Study 10, continued.

Once the boundary expression has collapsed, the non-degenerate branch of the spectrum is
cut out by a single equation.  Away from the odd multiples of π, where the cosine
vanishes, the vanishing of the collapsed expression is exactly tan(ω/2) = 4/ω.  That is
the form in which the branch is used and in which its asymptotics are read off.
-/
import Mathlib
import MathR3.Study10Trig

namespace MathR3.Study10

open Real

/-- Away from the zeros of the cosine, the branch is the root set of `tan(ω/2) = 4/ω`. -/
theorem vanishes_iff_tan {ω : ℝ} (hω : ω ≠ 0) (hc : cos (ω / 2) ≠ 0) :
    Hcnum ω = 0 ↔ tan (ω / 2) = 4 / ω := by
  unfold Hcnum
  rw [Real.tan_eq_sin_div_cos]
  constructor
  · intro h
    have h' : sin (ω / 2) * ω = 4 * cos (ω / 2) := by linarith
    field_simp
    linarith [h']
  · intro h
    field_simp at h
    linarith [h]

/-- At a zero of the cosine the expression is `sin(ω/2)·ω/2`, which is nonzero there,
so the two branches of the spectrum do not meet. -/
theorem nonzero_at_cos_zero {ω : ℝ} (hω : ω ≠ 0) (hc : cos (ω / 2) = 0) :
    Hcnum ω ≠ 0 := by
  have hs : sin (ω / 2) ≠ 0 := by
    intro h
    have := Real.sin_sq_add_cos_sq (ω / 2)
    rw [h, hc] at this
    norm_num at this
  unfold Hcnum
  rw [hc]
  simp only [mul_zero, sub_zero]
  exact div_ne_zero (mul_ne_zero hs hω) two_ne_zero

end MathR3.Study10
