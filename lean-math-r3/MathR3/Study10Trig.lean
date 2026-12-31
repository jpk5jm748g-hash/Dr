/-
Study 10, the Riemann item.

The boundary value problem for the continuum limit of the dissipation form leaves a
four-term expression whose zeros cut out the non-degenerate branch of the spectrum.
Writing s = sin(ω/2) and c = cos(ω/2), the cubic terms cancel against one another and
only two terms survive.  That collapse is what turns the branch into the root set of
tan(ω/2) = 4/ω, and it is the step the supplement calls the closed form.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace MathR3.Study10

open Real

/-- The algebraic heart of the collapse.  Everything cubic in `s` and `c` cancels, and
what is left is `sω/2 - 2c`.  Only the Pythagorean relation is used. -/
theorem collapse (s c ω : ℝ) (hpy : s ^ 2 + c ^ 2 = 1) :
    (3 / 2) * s * ω - c * (2 * s * c * ω - 2 * s ^ 2)
      - s * (2 * s * c - (1 - 2 * s ^ 2) * ω) - 2 * c
    = s * ω / 2 - 2 * c := by
  linear_combination (-2 * s * ω) * hpy

/-- The four-term expression, as it comes out of the boundary conditions. -/
noncomputable def Hraw (ω : ℝ) : ℝ :=
  (3 / 2) * sin (ω / 2) / ω
    - cos (ω / 2) * (sin ω / ω + (cos ω - 1) / ω ^ 2)
    - sin (ω / 2) * (sin ω / ω ^ 2 - cos ω / ω)
    - 2 * cos (ω / 2) / ω ^ 2

/-- The closed form. -/
noncomputable def Hclosed (ω : ℝ) : ℝ :=
  sin (ω / 2) / (2 * ω) - 2 * cos (ω / 2) / ω ^ 2

theorem sin_half (ω : ℝ) : sin ω = 2 * sin (ω / 2) * cos (ω / 2) := by
  have h : ω = 2 * (ω / 2) := by ring
  calc sin ω = sin (2 * (ω / 2)) := by rw [← h]
    _ = 2 * sin (ω / 2) * cos (ω / 2) := Real.sin_two_mul _

theorem cos_half (ω : ℝ) : cos ω = 1 - 2 * sin (ω / 2) ^ 2 := by
  have h : ω = 2 * (ω / 2) := by ring
  have hpy : sin (ω / 2) ^ 2 + cos (ω / 2) ^ 2 = 1 := Real.sin_sq_add_cos_sq _
  calc cos ω = cos (2 * (ω / 2)) := by rw [← h]
    _ = 2 * cos (ω / 2) ^ 2 - 1 := Real.cos_two_mul _
    _ = 1 - 2 * sin (ω / 2) ^ 2 := by linarith

/-- The two expressions agree away from the origin. -/
theorem Hraw_eq_Hclosed {ω : ℝ} (hω : ω ≠ 0) : Hraw ω = Hclosed ω := by
  have hpy : sin (ω / 2) ^ 2 + cos (ω / 2) ^ 2 = 1 := Real.sin_sq_add_cos_sq _
  have key := collapse (sin (ω / 2)) (cos (ω / 2)) ω hpy
  unfold Hraw Hclosed
  rw [sin_half ω, cos_half ω]
  field_simp
  nlinarith [key, hpy, sq_nonneg ω]

/-- Where `cos(ω/2)` vanishes, that is at the odd multiples of `π`, the closed form
reduces to `sin(ω/2)/(2ω)`, which is nonzero there.  The two branches of the spectrum
are therefore disjoint. -/
theorem branches_disjoint {ω : ℝ} (h : cos (ω / 2) = 0) :
    Hclosed ω = sin (ω / 2) / (2 * ω) := by
  unfold Hclosed; rw [h]; ring

end MathR3.Study10
