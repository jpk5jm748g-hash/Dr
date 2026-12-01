import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR8

theorem rail_margin (a : ℝ) (ha : a ≤ 65/64) :
    (5/4 : ℝ)^3 - a*(5/4) - 17/32 ≥ 39/256 := by linarith

theorem hold_margin (a : ℝ) (ha : 63/64 ≤ a) :
    -(9/32 : ℝ) - ((3/4 : ℝ)^3-a*(3/4)) ≥ 9/256 := by linarith

theorem branch_slope (a z : ℝ) (ha : a ≤ 65/64) (hz : 3/4 ≤ z) :
    43/64 ≤ 3*z^2-a := by
  have h : 0 ≤ (z-3/4)*(z+3/4) := mul_nonneg (by linarith) (by linarith)
  nlinarith

theorem projected_reset (d x y : ℝ) (h1 : x+y=d) (h2 : 3*x-y=0) :
    x=d/4 ∧ y=3*d/4 := by constructor <;> linarith

theorem skew_monotone (x y : ℝ) :
    x*(2*x+y)+y*(-x+2*y)=2*(x^2+y^2) := by ring

theorem skew_norm (x y : ℝ) :
    (2*x+y)^2+(-x+2*y)^2=5*(x^2+y^2) := by ring

theorem affine_iterate_safe (r : ℕ → ℝ) (a b E : ℝ) (ha : 0≤a)
    (h0 : r 0≤E) (hb : a*E+b≤E) (hs : ∀ n, r (n+1)≤a*r n+b) :
    ∀ n, r n≤E := by
  intro n
  induction n with
  | zero => exact h0
  | succ n ih =>
    exact le_trans (hs n) (le_trans (add_le_add_right (mul_le_mul_of_nonneg_left ih ha) b) hb)
end AMSR8
