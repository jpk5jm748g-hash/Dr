import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR10

theorem hold_range (p w c : ℝ) (hp : |p| ≤ 7/32) (hw : |w| ≤ 1/32)
    (hc : |c| ≤ 5/128) : |p+w-c| ≤ 37/128 := by
  rw [abs_le] at hp hw hc ⊢
  constructor <;> linarith [hp.1,hp.2,hw.1,hw.2,hc.1,hc.2]

theorem set_margin (w c : ℝ) (hw : |w| ≤ 1/32) (hc : |c| ≤ 5/128) :
    (55/128 : ℝ) ≤ 1/2+w-c := by
  rw [abs_le] at hw hc
  linarith [hw.1,hc.2]

theorem outer_secant (x y : ℝ) (hx : 3/4 ≤ x) (hy : 3/4 ≤ y) :
    (11/16 : ℝ) ≤ x^2+x*y+y^2-1 := by
  have h1 : 0 ≤ (x-3/4)*(x+3/4) := mul_nonneg (by linarith) (by linarith)
  have h2 : 0 ≤ (y-3/4)*(y+3/4) := mul_nonneg (by linarith) (by linarith)
  have h3 : 0 ≤ (x-3/4)*y := mul_nonneg (by linarith) (by linarith)
  nlinarith

theorem cubic_difference (x y : ℝ) :
    (x^3-x)-(y^3-y)=(x-y)*(x^2+x*y+y^2-1) := by ring
end AMSR10
