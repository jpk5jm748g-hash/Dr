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

/-- J.140 (b): for a non-positive threshold every positive stiffness is open. -/
theorem opens_always (B Z C d : ℝ) (hB : 0 < B) (hZ : 0 < Z) (hC : C ≤ 0) (hd : d ≠ 0) :
    C < B ^ 2 / (Z * d ^ 2) := by
  have : 0 < B ^ 2 / (Z * d ^ 2) := by positivity
  linarith

/-- J.124 (c): with a coupling of at least the charge the interval (J.174) is open. -/
theorem member_opens (e k D Z C d : ℝ) (he : 0 < e) (hk : 1 ≤ k) (hD : 0 < D) (hZ : 0 < Z)
    (hC : 0 < C) (hd : d ≠ 0) (h : |d| < e * D / √(Z * C)) :
    C < (e * k * D) ^ 2 / (Z * d ^ 2) := by
  have hk0 : 0 < k := by linarith
  rw [force_window (e * k * D) Z C d (by positivity) hZ hC hd]
  have hs : 0 < √(Z * C) := Real.sqrt_pos.mpr (by positivity)
  refine lt_of_lt_of_le h (div_le_div_of_nonneg_right ?_ hs.le)
  nlinarith [mul_pos he hD]

/-- J.124 (c): no opening in the interval excludes a coupling of at least the charge. -/
theorem null_excludes (e k D Z C d : ℝ) (he : 0 < e) (hD : 0 < D) (hZ : 0 < Z)
    (hC : 0 < C) (hd : d ≠ 0) (h : |d| < e * D / √(Z * C))
    (hn : (e * k * D) ^ 2 / (Z * d ^ 2) ≤ C) : k < 1 := by
  by_contra hk
  exact absurd (member_opens e k D Z C d he (not_lt.mp hk) hD hZ hC hd h) (not_lt.mpr hn)

/-- J.141 (a): in a circuit the coupling is tied to the stiffness and cancels. -/
theorem circuit_tied (q K : ℝ) (_ : 0 < K) : (-(q * K)) ^ 2 / K - q ^ 2 * K = 0 := by
  field_simp
  ring

/-- J.141 (b): a passive quadratic form bounds the coupling by the stiffness. -/
theorem passive_coupling (A b K : ℝ) (hK : 0 < K)
    (h : ∀ R Y : ℝ, 0 ≤ A * R ^ 2 + 2 * b * R * Y + K * Y ^ 2) : b ^ 2 ≤ A * K := by
  have h1 : 0 ≤ K * (A * K - b ^ 2) := by
    have := h K (-b)
    linarith [show A * K ^ 2 + 2 * b * K * (-b) + K * (-b) ^ 2 = K * (A * K - b ^ 2) by ring]
  linarith [nonneg_of_mul_nonneg_right h1 hK]

/-- J.141 (d): a coupling bounded below at small stiffness is not passive. -/
theorem retained_not_passive (A b K c : ℝ) (hc : 0 < c) (hb : c ≤ b) (hK : 0 < K)
    (hs : A * K < c ^ 2) : ∃ R Y : ℝ, A * R ^ 2 + 2 * b * R * Y + K * Y ^ 2 < 0 := by
  by_contra hn
  push_neg at hn
  have h1 := passive_coupling A b K hK hn
  have h2 : c ^ 2 ≤ b ^ 2 := pow_le_pow_left₀ hc.le hb 2
  linarith

/-- J.142 (b): a form that is even in the charged coordinate has no mixed term. -/
theorem neutral_uncoupled (A b K : ℝ)
    (h : ∀ R Y : ℝ, A * (-R) ^ 2 + 2 * b * (-R) * Y + K * Y ^ 2
      = A * R ^ 2 + 2 * b * R * Y + K * Y ^ 2) : b = 0 := by
  have := h 1 1
  linarith

/-- J.143 (d): the loop of flux and induced voltage of every generator avoids zero. -/
theorem generator_loop (P q : ℝ) (hP : 0 < P) :
    (P * cos q) ^ 2 + (P * sin q) ^ 2 = P ^ 2 ∧ 0 < (P * cos q) ^ 2 + (P * sin q) ^ 2 := by
  have h : (P * cos q) ^ 2 + (P * sin q) ^ 2 = P ^ 2 := by
    have := Real.sin_sq_add_cos_sq q
    calc (P * cos q) ^ 2 + (P * sin q) ^ 2 = P ^ 2 * (sin q ^ 2 + cos q ^ 2) := by ring
      _ = P ^ 2 := by rw [this, mul_one]
  exact ⟨h, by rw [h]; positivity⟩

end FreeEnergy
