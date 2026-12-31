import Mathlib

namespace MassBook

/-- Theorem 35.121 (i), Step 1: triangle and Cauchy-Schwarz inequality for the sum over the particles. -/
theorem t35_121_all (n : ℕ) (q m p : Fin n → ℝ) (A X : ℝ) (hm : ∀ j, 0 < m j)
    (hX : |X| ≤ ∑ j, (|q j| * A/Real.sqrt (m j))*(p j/Real.sqrt (m j))) :
    X^2 ≤ (∑ j, (q j)^2*A^2/m j)*(∑ j, (p j)^2/m j) := by
  have h1 : X^2 ≤ (∑ j, (|q j| * A/Real.sqrt (m j))*(p j/Real.sqrt (m j)))^2 := by
    rw [← sq_abs X]; exact pow_le_pow_left₀ (abs_nonneg X) hX 2
  refine h1.trans ((Finset.sum_mul_sq_le_sq_mul_sq Finset.univ _ _).trans (le_of_eq ?_))
  congr 1
  · refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [div_pow, mul_pow, sq_abs, Real.sq_sqrt (hm j).le]
  · refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [div_pow, Real.sq_sqrt (hm j).le]

/-- Theorem 35.121 (i): the ring attains the bound. -/
theorem t35_121_sharp (e h k me r : ℝ) (hme : me ≠ 0) (hr : r ≠ 0) :
    2*(h^2*k^2/(2*me*r^2))*(e^2/(4*Real.pi^2*r^2*me)) = (e*h*k/(2*Real.pi*me*r^2))^2 := by
  have := Real.pi_ne_zero
  field_simp; ring

/-- Theorem 35.137 (i): the payload sector has no weight after the pulse. -/
theorem t35_137_zero (M g : ℝ) : M*g*(Real.cos (Real.pi/2))^2 = 0 := by simp

/-- Theorem 35.137 (iii): the sum of the two weights does not change. -/
theorem t35_137_sum (M mD g t : ℝ) :
    M*g*(Real.cos t)^2 + (mD + M*(Real.sin t)^2)*g = (mD+M)*g := by
  have := Real.sin_sq_add_cos_sq t
  linear_combination (M*g)*this

end MassBook
