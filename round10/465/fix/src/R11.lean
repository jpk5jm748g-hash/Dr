import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR11

theorem mos_write_margin : (42/25 : ℝ)-(2883/2000)-(19/1000)-(1/100)=419/2000 := by norm_num
theorem mos_hold_margin : (17/125 : ℝ)-(19/1000)-(1/100)=107/1000 := by norm_num
theorem write_time_bound : (4080/419 : ℝ)+(2040/107)<30 := by norm_num
theorem retention_rate : ((3/5 : ℝ)-(6/25)-(3/50))/(6/5)=1/4 := by norm_num
theorem rc_path_bound (a b c d : ℝ) (ha : a≤199196/1000) (hb : b≤199196/1000)
    (hc : c≤199196/1000) (hd : d≤199196/1000) :
    264*(4*a+3*b+2*c+d+4*103/1000)/1000<527 := by linarith
theorem cascade_factor (z : ℝ) : z^3-z=z*(z-1)*(z+1) := by ring

theorem path_two (a b r s : ℝ) (hr : 0<r) (hs : 0<s) :
    (a+b)^2 ≤ (r+s)*(a^2/r+b^2/s) := by
  apply (le_of_mul_le_mul_right ?_ (mul_pos hr hs))
  have h1 : a^2/r*r = a^2 := by
    first
      | exact div_mul_cancel₀ (a^2) (ne_of_gt hr)
      | exact div_mul_cancel (a^2) (ne_of_gt hr)
      | field_simp
  have h2 : b^2/s*s = b^2 := by
    first
      | exact div_mul_cancel₀ (b^2) (ne_of_gt hs)
      | exact div_mul_cancel (b^2) (ne_of_gt hs)
      | field_simp
  have h : (r+s)*(a^2/r+b^2/s)*(r*s) = (r+s)*(s*a^2+r*b^2) := by
    calc (r+s)*(a^2/r+b^2/s)*(r*s) = (r+s)*((a^2/r*r)*s+(b^2/s*s)*r) := by ring
      _ = (r+s)*(s*a^2+r*b^2) := by rw [h1, h2] <;> ring
  rw [h]
  nlinarith [sq_nonneg (s*a-r*b)]
end AMSR11
