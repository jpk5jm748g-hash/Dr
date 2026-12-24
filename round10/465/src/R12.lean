import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR12

theorem reciprocal_difference (x y : ℝ) :
    (x^3-x-2*y)-(y^3-y-2*x)=(x-y)*(x^2+x*y+y^2+1) := by ring

theorem reciprocal_factor_positive (x y : ℝ) : 0<x^2+x*y+y^2+1 := by
  nlinarith [sq_nonneg (x+y/2), sq_nonneg y]

theorem radial_energy_lower (x y : ℝ) : (x^2+y^2)^2/2≤x^4+y^4 := by
  nlinarith [sq_nonneg (x^2-y^2)]

theorem radial_energy_upper (x y : ℝ) : x^4+y^4≤(x^2+y^2)^2 := by
  nlinarith [sq_nonneg (x*y)]

theorem angular_bound (x y : ℝ) : -((x^2+y^2)^2)≤4*x*y*(x^2-y^2) ∧ 4*x*y*(x^2-y^2)≤(x^2+y^2)^2 := by
  constructor <;> nlinarith [sq_nonneg (2*x*y+(x^2-y^2)), sq_nonneg (2*x*y-(x^2-y^2))]

theorem residual_margin : (4/1000:ℝ)+(1/5000)*(18004/1000)/(7998/10000)<1/100 := by norm_num

theorem rail_bias_margin : (8/1000:ℝ)*(17/10)>1/100 := by norm_num
end AMSR12
