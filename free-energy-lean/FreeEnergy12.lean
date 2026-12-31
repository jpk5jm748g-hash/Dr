import Mathlib
open Real
namespace FreeEnergy

/-- J.140 (a): the coupling is at least the charge. -/
theorem coupling_ge (q k : ℝ) (hq : 0 < q) (hk : 1 ≤ k) : q ≤ q * k ∧ q * k ≠ 0 := by
  constructor
  · nlinarith
  · positivity

/-- J.140 (b): the window of the detuning. -/
theorem force_window (B Z C d : ℝ) (hB : 0 ≤ B) (hZ : 0 < Z) (hC : 0 < C) (hd : d ≠ 0) :
    C < B ^ 2 / (Z * d ^ 2) ↔ |d| < B / √(Z * C) := by
  have hz : 0 < Z * C := by positivity
  have hs : 0 < √(Z * C) := Real.sqrt_pos.mpr hz
  rw [lt_div_iff₀ (by positivity), lt_div_iff₀ hs]
  have e : (|d| * √(Z * C)) ^ 2 = C * (Z * d ^ 2) := by
    rw [mul_pow, sq_abs, Real.sq_sqrt hz.le]; ring
  rw [← e]
  constructor
  · intro h; exact lt_of_pow_lt_pow_left₀ 2 hB h
  · intro h; exact pow_lt_pow_left₀ h (by positivity) two_ne_zero

/-- J.140 (b): every positive amplitude leaves an open window. -/
theorem small_force_opens (B Z C : ℝ) (hB : 0 < B) (hZ : 0 < Z) (hC : 0 < C) :
    0 < B / √(Z * C) := by
  have : 0 < √(Z * C) := Real.sqrt_pos.mpr (by positivity)
  positivity

/-- J.140 (c): at a fixed amplitude the depth passes every bound. -/
theorem depth_unbounded (B Z M T : ℝ) (hB : 0 < B) (hZ : 0 < Z) :
    ∃ d : ℝ, 0 < d ∧ T < B ^ 2 / (Z * d ^ 2) - M := by
  have hx : 0 < |T + M| + 1 := by positivity
  refine ⟨√(B ^ 2 / (Z * (|T + M| + 1))), Real.sqrt_pos.mpr (by positivity), ?_⟩
  rw [Real.sq_sqrt (by positivity)]
  have : B ^ 2 / (Z * (B ^ 2 / (Z * (|T + M| + 1)))) = |T + M| + 1 := by
    field_simp
  rw [this]; linarith [le_abs_self (T + M)]

/-- J.140 (d): the coupling per pair level. -/
theorem coupling_matched (g n b : ℝ) (hn : 0 < n) (h : g * √n = b) : g = b / √n := by
  have : √n ≠ 0 := (Real.sqrt_pos.mpr hn).ne'
  rw [eq_div_iff this]; exact h

end FreeEnergy
