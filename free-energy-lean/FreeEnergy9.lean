import Mathlib
open Real
namespace FreeEnergy

/-- J.132 (a): no mode softer than k0 means a valley. -/
theorem ordinary_closed (K w b k0 k : ℝ) (h0 : 0 < k0) (hk : k0 ≤ k) (h : w + b ^ 2 / k0 < K) :
    0 < K - w - b ^ 2 / k := by
  have : b ^ 2 / k ≤ b ^ 2 / k0 := div_le_div_of_nonneg_left (sq_nonneg b) h0 hk
  linarith

/-- J.132 (b): the window of the device. -/
theorem device_window (K w b k : ℝ) (hK : w < K) (hk : 0 < k) :
    K - w - b ^ 2 / k < 0 ↔ k < b ^ 2 / (K - w) := by
  have h : 0 < K - w := by linarith
  rw [lt_div_iff₀ h, sub_neg, lt_div_iff₀ hk, mul_comm]

/-- J.132 (b): the window is never empty. -/
theorem window_nonempty (C ka e : ℝ) (hC : 0 < C) (hka : 0 < ka) (he : 0 < e) :
    ∃ l : ℝ, 0 < l ∧ C * Real.exp (-(ka * l)) < e := by
  refine ⟨(|Real.log (C / e)| + 1) / ka, by positivity, ?_⟩
  have h1 : ka * ((|Real.log (C / e)| + 1) / ka) = |Real.log (C / e)| + 1 := by field_simp
  rw [h1]
  have h2 : Real.exp (-(|Real.log (C / e)| + 1)) < Real.exp (-Real.log (C / e)) :=
    Real.exp_lt_exp.mpr (by linarith [le_abs_self (Real.log (C / e))])
  have h3 : C * Real.exp (-Real.log (C / e)) = e := by
    rw [Real.exp_neg, Real.exp_log (by positivity)]; field_simp
  calc C * Real.exp (-(|Real.log (C / e)| + 1)) < C * Real.exp (-Real.log (C / e)) :=
        mul_lt_mul_of_pos_left h2 hC
    _ = e := h3

/-- J.132 (d): energies of modulus and mode at the edge of the window. -/
theorem edge_amplitude (D b k p : ℝ) (hk : k ≠ 0) (h : D = b ^ 2 / k) :
    1 / 2 * k * (-(b * p / k)) ^ 2 = 1 / 2 * D * p ^ 2 := by
  rw [h]; field_simp

/-- J.133, Step 2 and Step 4: count of states and the bound on the phases. -/
theorem circle_content : (12 + 52 - (8 + 24 + 3 + 5) : ℝ) = 24 ∧ (12 * (31 / 16) : ℝ) < 24 := by
  norm_num

/-- J.133, Step 5: the least phases are the same at every radius. -/
theorem same_phases (g r B d m : ℝ) (hg : 0 < g) (hr : 0 < r) (h : -m ≤ d) :
    g / r ^ 6 * (B - m) ≤ g / r ^ 6 * (B + d) :=
  mul_le_mul_of_nonneg_left (by linarith) (by positivity)

/-- J.134 (b): the displacement that a mode of limited energy can give. -/
theorem displacement_bound (D p e : ℝ) (hD : 0 < D) (h : 1 / 2 * D * p ^ 2 ≤ e) :
    |p| ≤ √(2 * e / D) := by
  apply Real.abs_le_sqrt
  rw [le_div_iff₀ hD]; linarith

end FreeEnergy
