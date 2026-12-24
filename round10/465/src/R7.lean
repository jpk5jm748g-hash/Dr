import Mathlib.Data.Real.Basic
import Mathlib.Tactic
namespace AMSR7

theorem fold_expansion (z w : ℝ) (h : 3*z*z=1) :
    (z+w)^3-(z+w)-(z^3-z)=3*z*w^2+w^3 := by
  calc
    _ = (3*z*z-1)*w+3*z*w^2+w^3 := by ring
    _ = _ := by rw [h]; ring

theorem fold_tangent (z dz dp : ℝ) (h : 3*z*z=1)
    (hd : dp=(3*z*z-1)*dz) : dp=0 := by rw [hd,h]; ring

theorem middle_orientation (z e : ℝ) (hz : -(1/3 : ℝ)≤z ∧ z≤1/3)
    (he : -(1/8 : ℝ)≤e ∧ e≤1/8) : 3*z^2-1+e≤ -(13/24 : ℝ) := by
  have h : 0 ≤ (z+1/3)*(1/3-z) := mul_nonneg (by linarith [hz.1]) (by linarith [hz.2])
  nlinarith [he.2, h]

theorem outer_orientation (z e : ℝ) (hz : (3/4 : ℝ)≤z) (he : -(1/8 : ℝ)≤e) :
    (9/16 : ℝ)≤3*z^2-1+e := by
  have h : 0 ≤ (z-3/4)*(z+3/4) := mul_nonneg (by linarith) (by linarith)
  nlinarith

theorem taylor_residual (x : ℝ) :
    (1-x+x^2/2-x^3/6+x^4/24)+(-1+x-x^2/2+x^3/6)=x^4/24 := by ring

theorem residual_step_bound (r : ℕ → ℝ) (a b E : ℝ) (ha : 0≤a)
    (h0 : r 0≤E) (hbudget : a*E+b≤E)
    (hs : ∀ n, r (n+1)≤a*r n+b) : ∀ n, r n≤E := by
  intro n
  induction n with
  | zero => exact h0
  | succ n ih =>
    exact le_trans (hs n) (le_trans (add_le_add_right (mul_le_mul_of_nonneg_left ih ha) b) hbudget)
end AMSR7
