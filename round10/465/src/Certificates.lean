import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/- Arithmetic sublemmas only; continuous-time semantics are proved in paper.tex.
   Run with `lake env lean Certificates.lean` in a Mathlib project.
   No sorry or axioms added. Toolchain not present in authoring environment. -/
namespace AMS

theorem adc_error (x y m : ℝ)
    (h1 : -(1/128 : ℝ) ≤ x-y) (h2 : x-y ≤ 1/128)
    (h3 : -(1/32 : ℝ) ≤ y-m) (h4 : y-m ≤ 1/32) :
    -(5/128 : ℝ) ≤ x-m ∧ x-m ≤ 5/128 := by
  constructor <;> linarith

theorem adc_low (x y t : ℝ) (h : y-x ≤ 1/128)
    (hg : x < t-1/128) : y < t := by linarith

theorem adc_high (x y t : ℝ) (h : x-y ≤ 1/128)
    (hg : t+1/128 < x) : t < y := by linarith

theorem amp_rate (g c : ℝ) (hg : 9/10 ≤ g) (hc : c ≤ 6/5) :
    (3/4 : ℝ)*c ≤ g := by linarith

theorem osc_gap (l h : ℝ) (hl₁ : 7/25 ≤ l) (hl₂ : l ≤ 8/25)
    (hh₁ : 17/25 ≤ h) (hh₂ : h ≤ 18/25) :
    9/25 ≤ h-l ∧ h-l ≤ 11/25 := by
  constructor <;> linarith

theorem buck_boundary (r : ℝ) (hr : 1/10 ≤ r) :
    -(7/5 : ℝ)*r^2 + (2/25)*r ≤ 0 := by
  have h0 : 0 ≤ r := by linarith
  have h1 : 0 ≤ (r-1/10)*r := mul_nonneg (by linarith) h0
  nlinarith

theorem buck_P_lower (x y : ℝ) :
    x^2+y^2 ≤ 3*x^2-2*x*y+2*y^2 := by
  nlinarith [sq_nonneg (x-y), sq_nonneg x]

theorem buck_P_upper (x y : ℝ) :
    3*x^2-2*x*y+2*y^2 ≤ 4*(x^2+y^2) := by
  nlinarith [sq_nonneg (x+y), sq_nonneg y]

end AMS

namespace AMS_R2

-- Finite-prefix closure kernel; flow/reset soundness remains a premise.
inductive Reach {S : Type} (init : S → Prop) (step : S → S → Prop) : S → Prop
  | initial (x : S) : init x → Reach init step x
  | next (x y : S) : Reach init step x → step x y → Reach init step y

theorem prefix_safe {S : Type} {init safe : S → Prop} {step : S → S → Prop}
    (hi : ∀ x, init x → safe x)
    (hs : ∀ x y, safe x → step x y → safe y)
    {x : S} (hr : Reach init step x) : safe x := by
  induction hr with
  | initial x hx => exact hi x hx
  | next x y _ hxy ih => exact hs x y ih hxy

theorem pwm_inward (r : ℝ) (hr : (1/10 : ℝ) ≤ r) :
    -(7/5 : ℝ)*r^2+(2121/20000)*r < 0 := by
  have h0 : 0 < r := by linarith
  have h1 : 0 < (7/5 : ℝ)*r-2121/20000 := by linarith
  nlinarith [mul_pos h0 h1]

theorem adc_resolution_budget : (17/2048 : ℝ)/(5/2048) < 4 := by norm_num

theorem ring_inward (x y u : ℝ) (hx : x ≤ 1/100) (hy : y ≤ 1/100)
    (hu : u ≤ 1/100) : -(2 : ℝ)/100+(x+y)/4+u < 0 := by linarith

end AMS_R2

namespace AMS_R3

-- Arithmetic obligations only. Continuous-time lemmas remain in paper.tex.
theorem pwm_margin (r : ℝ) (hr : (1/10 : ℝ) ≤ r) :
    -(7/5 : ℝ)*r^2+(689241/5000000)*r < 0 := by
  have hp : 0 < r := by linarith
  have hq : 0 < (7/5 : ℝ)*r-689241/5000000 := by linarith
  nlinarith [mul_pos hp hq]

theorem dac_adjacent (d e1 e2 : ℝ) (hd : (85/1600 : ℝ) ≤ d)
    (h1 : e1 ≤ 1/800) (h2 : -(1/800 : ℝ) ≤ e2) :
    (81/1600 : ℝ) ≤ d+e2-e1 := by linarith

theorem event_error (e : ℝ) (he : e ≤ 1/200) :
    (3/4 : ℝ)*e+1/1000 < 1/200 := by linarith

theorem leaf_test (x y : ℝ) :
    0 < x^2-2*x*y+y^2+1/10 := by nlinarith [sq_nonneg (x-y)]

end AMS_R3

namespace AMSR4
-- The paper supplies the real-time integrating-factor proof separately.
theorem charge_mass (c a v : ℝ) (hc : 4/5 ≤ c ∧ c ≤ 6/5)
    (ha : -(1/20 : ℝ) ≤ a ∧ a ≤ 1/20)
    (hv : 7/10 ≤ v ∧ v ≤ 11/10) :
    189/250 ≤ c*(1+a*v) ∧ c*(1+a*v) ≤ 633/500 := by
  have hv0 : 0 ≤ v := by linarith [hv.1]
  have h1 : -(11/200 : ℝ) ≤ a*v := by
    calc
      -(11/200 : ℝ) ≤ -(1/20 : ℝ)*v := by linarith [hv.2]
      _ ≤ a*v := mul_le_mul_of_nonneg_right ha.1 hv0
  have h2 : a*v ≤ (11/200 : ℝ) := by
    calc
      a*v ≤ (1/20 : ℝ)*v := mul_le_mul_of_nonneg_right ha.2 hv0
      _ ≤ 11/200 := by linarith [hv.2]
  have hc0 : 0 ≤ c := by linarith [hc.1]
  have h3 : (189/200 : ℝ) ≤ 1+a*v := by linarith
  have h4 : 1+a*v ≤ (211/200 : ℝ) := by linarith
  constructor
  · calc
      (189/250 : ℝ) = (4/5)*(189/200) := by norm_num
      _ ≤ c*(189/200) := mul_le_mul_of_nonneg_right hc.1 (by norm_num)
      _ ≤ c*(1+a*v) := mul_le_mul_of_nonneg_left h3 hc0
  · calc
      c*(1+a*v) ≤ c*(211/200) := mul_le_mul_of_nonneg_left h4 hc0
      _ ≤ (6/5)*(211/200) := mul_le_mul_of_nonneg_right hc.2 (by norm_num)
      _ = 633/500 := by norm_num

theorem fold_tangent (z dx dz : ℝ) (hz : z = 0) (h : dx = 2*z*dz) : dx = 0 := by
  simpa [hz] using h
end AMSR4

/- R5 selected algebraic/inductive lemmas; no local Lean execution. -/
namespace AMSR5

theorem charge_balance (c d u v w : ℝ)
    (h : (c+d)*w = c*u+d*v) : c*(w-u)+d*(w-v)=0 := by
  calc
    c*(w-u)+d*(w-v) = (c+d)*w-(c*u+d*v) := by ring
    _ = 0 := by rw [h]; ring

theorem charge_mass_perturb (m e : ℝ)
    (hm : 189/250 ≤ m ∧ m ≤ 633/500)
    (he : -(1/100 : ℝ) ≤ e ∧ e ≤ 1/100) :
    373/500 ≤ m+e ∧ m+e ≤ 319/250 := by
  constructor <;> linarith [hm.1, hm.2, he.1, he.2]

theorem reset_sequence (r : ℕ → ℝ) (a b E : ℝ)
    (ha : 0 ≤ a) (h0 : r 0 ≤ E) (hbudget : a*E+b ≤ E)
    (hs : ∀ n, r (n+1) ≤ a*r n+b) : ∀ n, r n ≤ E := by
  intro n
  induction n with
  | zero => exact h0
  | succ n ih =>
    calc
      r (n+1) ≤ a*r n+b := hs n
      _ ≤ a*E+b := add_le_add_right (mul_le_mul_of_nonneg_left ih ha) b
      _ ≤ E := hbudget
end AMSR5

/- R6 analytic arithmetic leaves; the continuous-time argument is in the paper. -/
namespace AMSR6

theorem quartic_bregman (u v : ℝ) :
    v^4-u^4-4*u^3*(v-u) = (v-u)^2*(v^2+2*v*u+3*u^2) := by ring

theorem reset_energy (u v p q w z b lam : ℝ)
    (hq : q=p-lam) (hv : v=b) :
    (v*q-z)-(u*p-w) = -b*lam-(z-w-p*(v-u)) := by
  rw [hq, ← hv]
  ring

theorem cubic_gap (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) (h : v ≤ u) :
    (u-v)^3 ≤ u^3-v^3 := by
  have hp : 0 ≤ 3*u*v*(u-v) := mul_nonneg (mul_nonneg (mul_nonneg (by norm_num : (0 : ℝ) ≤ 3) hu) hv) (sub_nonneg.mpr h)
  nlinarith only [hp]

end AMSR6
