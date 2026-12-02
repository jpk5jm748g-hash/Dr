import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR9

theorem fold_factor (r z : ℝ) (h : 3*r*r=1) :
    (z^3-z)-(r^3-r)=(z-r)^2*(z+2*r) := by
  calc
    _ = (z-r)^2*(z+2*r)+(3*r*r-1)*(z-r) := by ring
    _ = _ := by rw [h]; ring

theorem outer_slope (z : ℝ) (h₁ : (3/4:ℝ)≤z) (h₂ : z≤5/4) :
    (11/16:ℝ)≤3*z^2-1 ∧ 3*z^2-1≤59/16 := by
  have h₃ : 0≤(z-3/4)*(z+3/4) := mul_nonneg (by linarith) (by linarith)
  have h₄ : 0≤(5/4-z)*(5/4+z) := mul_nonneg (by linarith) (by linarith)
  constructor <;> nlinarith

theorem ladder_coercivity (x y : ℝ) :
    (3/8:ℝ)*(x^2+y^2)≤x^2+(x-y)^2 := by
  nlinarith [sq_nonneg (13*x-8*y), sq_nonneg y]

theorem auxiliary_conservation (z p h s k q : ℝ)
    (hh : h=p-(z^3-z)) (hq : q=p+k*s) : z^3-z+k*s+h=q := by
  rw [hh,hq]; ring

theorem reset_distinct : ∃ x y : ℝ, x≠y ∧ x^3-x=0 ∧ y^3-y=0 := by
  refine ⟨-1,1,?_,?_,?_⟩ <;> norm_num
end AMSR9
