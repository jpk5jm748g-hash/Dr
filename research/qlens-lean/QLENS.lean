import Mathlib
/-! Machine-checked core steps of the Q-LENS paper. Every theorem names the statement of the paper whose decisive step it is. -/
namespace QLENS
open scoped InnerProductSpace ComplexOrder

/-- Section 40 (basis of all RF certificates): an operator with `Re⟨Q,BQ⟩ ≥ ‖Q‖²` is stable with constant 1. -/
theorem accretive_stable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (B : H →ₗ[ℂ] H)
    (h : ∀ q, ‖q‖ ^ 2 ≤ (⟪q, B q⟫_ℂ).re) (q : H) : ‖q‖ ≤ ‖B q‖ := by
  have h1 := h q
  have h2 : (⟪q, B q⟫_ℂ).re ≤ ‖q‖ * ‖B q‖ := (Complex.re_le_norm _).trans (norm_inner_le_norm _ _)
  rcases eq_or_lt_of_le (norm_nonneg q) with h0 | h0
  · rw [← h0]; exact norm_nonneg _
  · by_contra hc
    push_neg at hc
    nlinarith

/-- Section 40: consequently a residual bounds the error, `‖q - q'‖ ≤ ‖Bq - Bq'‖`. -/
theorem residual_bounds_error {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (B : H →ₗ[ℂ] H)
    (h : ∀ q, ‖q‖ ^ 2 ≤ (⟪q, B q⟫_ℂ).re) (q q' : H) : ‖q - q'‖ ≤ ‖B q - B q'‖ := by
  rw [← map_sub]; exact accretive_stable B h _

/-- Theorem 40.1: one step `1 - tB` contracts by `1 - 2t + t²M²`. -/
theorem step_contracts {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (B : H →ₗ[ℂ] H) (M t : ℝ) (ht : 0 ≤ t)
    (h : ∀ q, ‖q‖ ^ 2 ≤ (⟪q, B q⟫_ℂ).re) (hM : ∀ q, ‖B q‖ ≤ M * ‖q‖) (q : H) :
    ‖q - (t : ℂ) • B q‖ ^ 2 ≤ (1 - 2 * t + t ^ 2 * M ^ 2) * ‖q‖ ^ 2 := by
  have e := norm_sub_sq (𝕜 := ℂ) q ((t : ℂ) • B q)
  rw [inner_smul_right, norm_smul] at e
  have e2 : RCLike.re ((t : ℂ) * ⟪q, B q⟫_ℂ) = t * (⟪q, B q⟫_ℂ).re := by simp
  rw [e2] at e
  have h3 : ‖(t : ℂ)‖ = t := by simp [abs_of_nonneg ht]
  rw [h3] at e
  have h4 := h q
  have h5 := hM q
  have h6 : ‖B q‖ ^ 2 ≤ (M * ‖q‖) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h5 2
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_left h4 ht, mul_le_mul_of_nonneg_left h6 (sq_nonneg t)]

/-- Theorem 103.1(a): the energy inequality gives `‖e‖ ≤ r/s`. -/
theorem trial_field_error (e r s : ℝ) (he : 0 ≤ e) (hs : 0 < s) (hr : 0 ≤ r) (h : s * e ^ 2 ≤ r * e) : e ≤ r / s := by
  rw [le_div_iff₀ hs]
  rcases eq_or_lt_of_le he with h0 | h0
  · rw [← h0]; simpa using hr
  · by_contra hc
    push_neg at hc
    nlinarith

/-- Theorem 94.1: the error of the n-th order grows only linearly, `‖Mⁿ - M₀ⁿ‖ ≤ n ε` for contractions. -/
theorem linear_growth {R : Type*} [NormedRing R] [NormOneClass R] (a b : R) (ε : ℝ) (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1)
    (h : ‖a - b‖ ≤ ε) (n : ℕ) : ‖a ^ n - b ^ n‖ ≤ n * ε := by
  induction n with
  | zero => simp
  | succ n ih =>
    have e : a ^ (n + 1) - b ^ (n + 1) = a ^ n * (a - b) + (a ^ n - b ^ n) * b := by
      rw [pow_succ, pow_succ]; noncomm_ring
    have h1 : ‖a ^ n‖ ≤ 1 := (norm_pow_le a n).trans (pow_le_one₀ (norm_nonneg _) ha)
    have h2 : ‖a ^ n * (a - b)‖ ≤ ε := by
      calc _ ≤ ‖a ^ n‖ * ‖a - b‖ := norm_mul_le _ _
        _ ≤ 1 * ε := mul_le_mul h1 h (norm_nonneg _) zero_le_one
        _ = ε := one_mul _
    have h3 : ‖(a ^ n - b ^ n) * b‖ ≤ n * ε := by
      calc _ ≤ ‖a ^ n - b ^ n‖ * ‖b‖ := norm_mul_le _ _
        _ ≤ ‖a ^ n - b ^ n‖ * 1 := mul_le_mul_of_nonneg_left hb (norm_nonneg _)
        _ ≤ n * ε := by simpa using ih
    rw [e]; push_cast
    calc _ ≤ ‖a ^ n * (a - b)‖ + ‖(a ^ n - b ^ n) * b‖ := norm_add_le _ _
      _ ≤ (n + 1) * ε := by linarith

/-- Section 13, one pair of modes: four phases 0, 90, 180, 270 degrees. `p = G_ii + G_jj`, `x + iy = G_ij`. -/
theorem four_phases (p x y : ℝ) :
    (p + 2*x)^2 + (p + 2*y)^2 + (p - 2*x)^2 + (p - 2*y)^2 = 4*p^2 + 8*(x^2 + y^2) := by ring

/-- Section 13: the 28 intensities (4 single modes with weight 1/7, 6 pairs times 4 phases with weight 1/14) determine all
16 real parameters with the smallest singular value 1/7: the sum of squares of the intensities is at least 1/49 of the squared Frobenius norm. -/
theorem analyzer_28 (g : Fin 4 → ℝ) (x y : Fin 6 → ℝ) :
    let P : Fin 6 → ℝ := ![g 0 + g 1, g 0 + g 2, g 0 + g 3, g 1 + g 2, g 1 + g 3, g 2 + g 3]
    (1/49 : ℝ) * ((∑ i, g i ^ 2) + 2 * ∑ k, (x k ^ 2 + y k ^ 2)) ≤
      (∑ i, (g i / 7) ^ 2) + ∑ k, (((P k + 2 * x k)/14)^2 + ((P k + 2 * y k)/14)^2 + ((P k - 2 * x k)/14)^2 + ((P k - 2 * y k)/14)^2) := by
  intro P
  have e : (∑ i, (g i / 7) ^ 2) + ∑ k, (((P k + 2 * x k)/14)^2 + ((P k + 2 * y k)/14)^2 + ((P k - 2 * x k)/14)^2 + ((P k - 2 * y k)/14)^2)
      = (1/49 : ℝ) * ((∑ i, g i ^ 2) + 2 * ∑ k, (x k ^ 2 + y k ^ 2)) + (1/49) * ∑ k, P k ^ 2 := by
    simp only [Fin.sum_univ_four, Fin.sum_univ_six]; ring
  rw [e]
  have : 0 ≤ ∑ k, P k ^ 2 := Finset.sum_nonneg (fun k _ => sq_nonneg _)
  linarith

/-- The bound 1/7 is attained (a purely off-diagonal matrix), so it is the smallest singular value. -/
theorem analyzer_28_sharp : ∃ (x : Fin 6 → ℝ), x ≠ 0 ∧
    (1/49 : ℝ) * (2 * ∑ k, x k ^ 2) = ∑ k, ((2 * x k / 14)^2 + (0/14:ℝ)^2 + (-2 * x k/14)^2 + (0/14:ℝ)^2) := by
  refine ⟨fun _ => 1, ?_, ?_⟩
  · intro h; simpa using congrFun h 0
  · simp; norm_num

/-- Theorem 8.1: mean displaced photon number bounds the fidelity from below, `p₀ ≥ 1 - Σ n pₙ`. -/
theorem fidelity (N : ℕ) (p : ℕ → ℝ) (hp : ∀ n, 0 ≤ p n) (h1 : ∑ n ∈ Finset.range (N+1), p n = 1) :
    1 - ∑ n ∈ Finset.range (N+1), (n:ℝ) * p n ≤ p 0 := by
  rw [← h1, Finset.sum_range_succ', Finset.sum_range_succ' (fun n => (n:ℝ) * p n)]
  have : ∑ n ∈ Finset.range N, p (n+1) ≤ ∑ n ∈ Finset.range N, ((n+1 : ℕ):ℝ) * p (n+1) := by
    apply Finset.sum_le_sum; intro n _
    have : (1:ℝ) ≤ ((n+1 : ℕ):ℝ) := by push_cast; linarith [Nat.cast_nonneg (α := ℝ) n]
    nlinarith [hp (n+1)]
  simp only [Nat.cast_zero, zero_mul, add_zero]; linarith

/-- Theorem 104.1(c): a quantity outside the span of the effects is invisible. There is a direction that no record sees and that changes it. -/
theorem invisible {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]
    (S : Submodule ℝ V) (X : V) (hX : X ∉ S) : ∃ Y : V, (∀ F ∈ S, ⟪F, Y⟫_ℝ = 0) ∧ ⟪X, Y⟫_ℝ ≠ 0 := by
  by_contra hc
  push_neg at hc
  apply hX
  rw [← S.orthogonal_orthogonal, Submodule.mem_orthogonal]
  intro Y hY
  rw [real_inner_comm]
  exact hc Y (fun F hF => (Submodule.mem_orthogonal S Y).1 hY F hF)

/-- Proposition 104.4: the determinant of the three-flavour matrix is -1/3 for every weak mixing angle. -/
theorem three_flavours (s : ℝ) :
    Matrix.det !![(2/3:ℝ), -1/3, -1/3; -1/3, 2/3, -1/3; 1 - 8/3*s, -1 + 4/3*s, -1 + 4/3*s] = -1/3 := by
  rw [Matrix.det_fin_three]; simp; ring

/-- Theorem 104.9: a positive spectrum at negative frequencies makes the response a lower limit of the fluctuations. -/
theorem floor {n : Type*} [Fintype n] (S T X : Matrix n n ℂ) (hT : T.PosSemidef) (h : S - T = X) : (S - X).PosSemidef := by
  have : S - X = T := by rw [← h]; abel
  rw [this]; exact hT

/-- Theorem 104.14(a), decisive step: positivity of the matrix [[S₁, c+ik],[c-ik, S₂]] forces `S₁S₂ ≥ c² + k²`. -/
theorem classical_threshold (S₁ S₂ c k : ℝ)
    (h : ∀ a u v : ℝ, 0 ≤ S₁ * a^2 + S₂ * (u^2 + v^2) + 2 * a * (c * u + k * v)) : c^2 + k^2 ≤ S₁ * S₂ := by
  have h1 : 0 ≤ S₁ := by simpa using h 1 0 0
  have h2 : 0 ≤ S₂ := by simpa using h 0 1 0
  rcases eq_or_lt_of_le h2 with h0 | h0
  · by_contra hc
    push_neg at hc
    rw [← h0, mul_zero] at hc
    have hn := h 1 (-c * ((S₁+1)/(2*(c^2+k^2)))) (-k * ((S₁+1)/(2*(c^2+k^2))))
    rw [← h0] at hn
    have e : S₁ * 1^2 + 0 * ((-c * ((S₁+1)/(2*(c^2+k^2))))^2 + (-k * ((S₁+1)/(2*(c^2+k^2))))^2)
        + 2*1*(c * (-c * ((S₁+1)/(2*(c^2+k^2)))) + k * (-k * ((S₁+1)/(2*(c^2+k^2))))) = -1 := by
      have : c^2+k^2 ≠ 0 := ne_of_gt hc
      field_simp; ring
    linarith
  · have hn := h S₂ (-c) (-k)
    have e : S₁ * S₂^2 + S₂ * ((-c)^2 + (-k)^2) + 2*S₂*(c * (-c) + k * (-k)) = S₂ * (S₁*S₂ - (c^2+k^2)) := by ring
    rw [e] at hn
    have := nonneg_of_mul_nonneg_right hn h0
    linarith

/-- Theorem 104.14(a) with both signs of the transposed coupling: correlated noise does not help. -/
theorem classical_threshold_both (S₁ S₂ c k : ℝ) (hp : c^2 + k^2 ≤ S₁*S₂) : k^2 ≤ S₁ * S₂ := by nlinarith [sq_nonneg c]

/-- Theorem 104.14(b): measurement and feedback reach the threshold exactly. -/
theorem threshold_attained (S₁ S₂ q : ℝ) (h1 : 0 < S₁) (h2 : 0 < S₂) (h : S₁ * S₂ = q^2) :
    S₁/2 + q^2/(4*(S₂/2)) = S₁ ∧ S₂/2 + q^2/(4*(S₁/2)) = S₂ := by
  rw [← h]; constructor <;> field_simp <;> ring

/-- Integer comparisons that decide the polynomial degrees of Theorems 41.1, 43.1, 44.1 and 45.1. -/
theorem degree_41 : 200000 * 3599 ^ 21971 < 3601 ^ 21971 := by
  set_option exponentiation.threshold 100000 in decide +kernel
theorem degree_43 : 200000 * 1434 ^ 8758 < 1436 ^ 8758 := by
  set_option exponentiation.threshold 100000 in decide +kernel
theorem degree_44 : 200000 * 859 ^ 5249 < 861 ^ 5249 := by
  set_option exponentiation.threshold 100000 in decide +kernel
theorem degree_45 : 200000 * 295 ^ 3607 < 296 ^ 3607 := by
  set_option exponentiation.threshold 100000 in decide +kernel

#print axioms accretive_stable
#print axioms step_contracts
#print axioms trial_field_error
#print axioms linear_growth
#print axioms analyzer_28
#print axioms analyzer_28_sharp
#print axioms fidelity
#print axioms invisible
#print axioms three_flavours
#print axioms floor
#print axioms classical_threshold
#print axioms threshold_attained
#print axioms degree_41
#print axioms degree_43
#print axioms degree_44
#print axioms degree_45
#print axioms residual_bounds_error
#print axioms classical_threshold_both
end QLENS
