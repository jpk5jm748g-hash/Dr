import Mathlib
/-! Machine-checked steps of statements in all parts of the Q-LENS paper. The name of the statement is given before each theorem. -/
namespace QPAPER
open scoped InnerProductSpace ComplexOrder

/-! ### Part I -/
/-- Proposition 3.15: the two coefficients from two times. -/
theorem p3_15 (β l T₁ T₂ : ℝ) (h : T₂ - T₁ ≠ 0) :
    (T₂ * (β + l * T₁) - T₁ * (β + l * T₂)) / (T₂ - T₁) = β ∧ ((β + l * T₂) - (β + l * T₁)) / (T₂ - T₁) = l := by
  constructor
  · rw [div_eq_iff h]; ring
  · rw [div_eq_iff h]; ring

/-- Proposition 3.17: the bilinear coefficient from four contrasts. -/
theorem p3_17 (α c l κ O₀ O₁ T₁ T₂ : ℝ) (hO : O₁ - O₀ ≠ 0) (hT : T₂ - T₁ ≠ 0) :
    (((α + c * O₁ + l * T₂ + κ * O₁ * T₂) - (α + c * O₀ + l * T₂ + κ * O₀ * T₂))
      - ((α + c * O₁ + l * T₁ + κ * O₁ * T₁) - (α + c * O₀ + l * T₁ + κ * O₀ * T₁))) / ((O₁ - O₀) * (T₂ - T₁)) = κ := by
  rw [div_eq_iff (mul_ne_zero hO hT)]; ring

/-- Proposition 3.28: a product of second-order phases appears as a fourth-order population signal. -/
theorem p3_28 (p a b : ℝ) :
    (Real.sin (p + a + b) - Real.sin (p + a - b) - Real.sin (p - a + b) + Real.sin (p - a - b)) / 4
      = -(Real.sin p * Real.sin a * Real.sin b) := by
  simp only [Real.sin_add, Real.sin_sub, Real.cos_add, Real.cos_sub]; ring

/-- Proposition 3.22, 4.7.1: only the sum of two parameters with the same response enters. -/
theorem p3_22 {V Y : Type*} (law : ℝ → Y) (η ξ s : ℝ) : law ((η + s) + (ξ - s)) = law (η + ξ) := by
  congr 1; ring

/-! ### Parts II and III -/
/-- Theorem 14.3.1: the two-plane system is invertible if `sin (k d) ≠ 0`. -/
theorem t14_3 (x : ℝ) (h : Real.sin x ≠ 0) :
    Matrix.det !![(1:ℂ), 1; Complex.exp (x * Complex.I), Complex.exp (-(x * Complex.I))] ≠ 0 := by
  rw [Matrix.det_fin_two_of]
  have e1 : Complex.exp (x * Complex.I) = Complex.cos x + Complex.sin x * Complex.I := Complex.exp_mul_I _
  have e2 : Complex.exp (-(x * Complex.I)) = Complex.cos x - Complex.sin x * Complex.I := by
    rw [← neg_mul, Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg]; ring
  rw [e1, e2]
  have : (1:ℂ) * (Complex.cos x - Complex.sin x * Complex.I) - 1 * (Complex.cos x + Complex.sin x * Complex.I)
      = -2 * Complex.I * Complex.sin x := by ring
  rw [this]
  have hs : Complex.sin (x:ℂ) ≠ 0 := by rw [← Complex.ofReal_sin]; exact_mod_cast h
  exact mul_ne_zero (mul_ne_zero (by norm_num) Complex.I_ne_zero) hs

/-- Theorem 15.2.1, 17.5.1: the nearest point of a convex set is not farther from a point of the set. -/
theorem t15_2 {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (x p g : H)
    (h : ⟪x - p, g - p⟫_ℝ ≤ 0) : ‖p - g‖ ≤ ‖x - g‖ := by
  have e : x - g = (x - p) - (g - p) := by abel
  have h1 := norm_sub_sq_real (x - p) (g - p)
  rw [← e] at h1
  have h2 : ‖p - g‖ = ‖g - p‖ := norm_sub_rev _ _
  rw [h2]
  apply le_of_sq_le_sq _ (norm_nonneg _)
  nlinarith [sq_nonneg ‖x - p‖]

/-- Theorem 15.5.1: the null vector of the three click probabilities and of the normalization. -/
theorem t15_5 : ((441:ℚ) - 2949 + 6568 - 6060 + 2000 = 0) ∧
    (∀ x ∈ [(49/50:ℚ), 3/4, 3/10], 441 - 2949 * x + 6568 * x^2 - 6060 * x^3 + 2000 * x^4 = 0) := by
  constructor
  · norm_num
  · intro x hx; simp only [List.mem_cons, List.mem_nil_iff, or_false] at hx
    rcases hx with rfl | rfl | rfl <;> norm_num

/-- Theorem 16.9.1: no evaluation separates states with equal records. -/
theorem t16_9 {X Y Z : Type*} (F : X → Y) (P : Y → Z) (a b : X) (h : F a = F b) : P (F a) = P (F b) := by rw [h]

/-- Theorem 19.5.1: a cross-coupling `E` lowers the smallest singular value by at most its norm. -/
theorem t19_5 {V W : Type*} [NormedAddCommGroup V] [NormedAddCommGroup W] (A E : V → W) (s η : ℝ)
    (h0 : ∀ x, s * ‖x‖ ≤ ‖A x‖) (hE : ∀ x, ‖E x‖ ≤ η * ‖x‖) (x : V) : (s - η) * ‖x‖ ≤ ‖A x + E x‖ := by
  have h1 : ‖A x‖ ≤ ‖A x + E x‖ + ‖E x‖ := by
    calc ‖A x‖ = ‖(A x + E x) - E x‖ := by rw [add_sub_cancel_right]
      _ ≤ _ := norm_sub_le _ _
  nlinarith [h0 x, hE x]

/-- Corollary 26.2.2: budget of each of the 29 modes. -/
theorem t26_2 (η : Fin 29 → ℝ) (e : ℝ) (h : ∀ i, η i ^ 2 ≤ e ^ 2 / 29) : ∑ i, η i ^ 2 ≤ e ^ 2 := by
  calc ∑ i, η i ^ 2 ≤ ∑ _i : Fin 29, e ^ 2 / 29 := Finset.sum_le_sum fun i _ => h i
    _ = e ^ 2 := by simp; ring

/-! ### Parts IV and V -/
/-- Theorem 32.1: a cube of half-side `d` with divergence at least `l`. -/
theorem t32_1 (d l : ℝ) (hd : d ≠ 0) : l * (2 * d) ^ 3 / (6 * (2 * d) ^ 2) = d * l / 3 := by
  field_simp; ring

/-- Proposition 35.2: exact change of the scattering operator. -/
theorem p35_2 {V : Type*} [AddCommGroup V] [Module ℂ V] (A₁ A₂ : V →ₗ[ℂ] V) (E W₁ W₂ : V)
    (h1 : W₁ = A₁ (E + W₁)) (h2 : W₂ = A₂ (E + W₂)) : (W₂ - W₁) - A₂ (W₂ - W₁) = A₂ (E + W₁) - A₁ (E + W₁) := by
  have e : A₂ (W₂ - W₁) = A₂ (E + W₂) - A₂ (E + W₁) := by rw [← map_sub]; congr 1; abel
  rw [e, ← h2, ← h1]; abel

/-- Proposition 36.1, Theorem 38.2: a jump forces a residual of half its size on one side. -/
theorem p36_1 {V : Type*} [NormedAddCommGroup V] (a b : V) (r : ℝ) (ha : ‖a‖ ≤ r) (hb : ‖b‖ ≤ r) : ‖a - b‖ / 2 ≤ r := by
  have := norm_sub_le a b; linarith

/-- Theorem 38.1: the scale factors with balanced power form a circle. -/
theorem t38_1 (a b B x y : ℝ) (hB : B ≠ 0) :
    x * b + y * a - B * (x ^ 2 + y ^ 2) = 0 ↔ (x - b / (2 * B)) ^ 2 + (y - a / (2 * B)) ^ 2 = (a ^ 2 + b ^ 2) / (4 * B ^ 2) := by
  have e : (x - b / (2 * B)) ^ 2 + (y - a / (2 * B)) ^ 2 - (a ^ 2 + b ^ 2) / (4 * B ^ 2)
      = -(x * b + y * a - B * (x ^ 2 + y ^ 2)) / B := by field_simp; ring
  constructor
  · intro h; rw [h] at e; simp at e; linarith
  · intro h; rw [h, sub_self] at e
    have := (div_eq_zero_iff.mp e.symm).resolve_right hB
    linarith

/-- Theorem 40.1: the number of steps suffices for the target `10⁻⁵`. -/
theorem t40_1 : Real.exp (-(300000000 / (2 * 3600 ^ 2) : ℝ)) < 1 / 100000 := by
  rw [Real.exp_neg, inv_eq_one_div]
  apply one_div_lt_one_div_of_lt (by norm_num)
  have h1 : (2.7182818283 : ℝ) < Real.exp 1 := Real.exp_one_gt_d9
  have h2 : (1 + 0.574 + 0.574 ^ 2 / 2 : ℝ) ≤ Real.exp 0.574 := Real.quadratic_le_exp_of_nonneg (by norm_num)
  have h3 : Real.exp 1 ^ 11 = Real.exp 11 := by rw [← Real.exp_nat_mul]; norm_num
  have h4 : (2.7182818283 : ℝ) ^ 11 ≤ Real.exp 1 ^ 11 := pow_le_pow_left₀ (by norm_num) h1.le 11
  calc (100000 : ℝ) < 2.7182818283 ^ 11 * (1 + 0.574 + 0.574 ^ 2 / 2) := by norm_num
    _ ≤ Real.exp 11 * Real.exp 0.574 := by
        rw [← h3]; exact mul_le_mul h4 h2 (by norm_num) (by positivity)
    _ = Real.exp 11.574 := by rw [← Real.exp_add]; norm_num
    _ ≤ _ := Real.exp_le_exp.mpr (by norm_num)

/-! ### Parts VI and VII -/
/-- Theorem 68.1: any 25 orders miss at least two of the orders -13, ..., 13. -/
theorem t68_1 (S : Finset ℤ) (h : S.card ≤ 25) : 2 ≤ (Finset.Icc (-13 : ℤ) 13 \ S).card := by
  have h1 := Finset.le_card_sdiff S (Finset.Icc (-13 : ℤ) 13)
  have h2 : (Finset.Icc (-13 : ℤ) 13).card = 27 := by simp
  omega

/-- Lemma 78.1: the defect after a polynomial correction. -/
theorem l78_1 {R : Type*} [Ring R] (A B p d q : R) (h : A * B = 1) :
    d - A * (q + B * ((1 - p) * (d - A * q))) = p * (d - A * q) := by
  have e : A * (B * ((1 - p) * (d - A * q))) = (1 - p) * (d - A * q) := by rw [← mul_assoc, h, one_mul]
  rw [mul_add, e]; noncomm_ring

/-- Theorem 90.2: the two parts of the certificate stay below 12.60. -/
theorem t90_2 : Real.sqrt (5.442 ^ 2 + 11.360752 ^ 2) < 12.60 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- Theorem 93.1: errors of three contractions add. -/
theorem t93_1 {R : Type*} [NormedRing R] (c c' k k' t t' : R) (hk : ‖k‖ ≤ 1) (ht : ‖t‖ ≤ 1) (hc' : ‖c'‖ ≤ 1) (hk' : ‖k'‖ ≤ 1) :
    ‖c * k * t - c' * k' * t'‖ ≤ ‖c - c'‖ + ‖k - k'‖ + ‖t - t'‖ := by
  have e : c * k * t - c' * k' * t' = (c - c') * (k * t) + c' * ((k - k') * t) + c' * (k' * (t - t')) := by noncomm_ring
  have a1 : ‖(c - c') * (k * t)‖ ≤ ‖c - c'‖ := by
    calc _ ≤ ‖c - c'‖ * ‖k * t‖ := norm_mul_le _ _
      _ ≤ ‖c - c'‖ * 1 := by
          apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
          exact (norm_mul_le _ _).trans (mul_le_one₀ hk (norm_nonneg _) ht)
      _ = _ := mul_one _
  have a2 : ‖c' * ((k - k') * t)‖ ≤ ‖k - k'‖ := by
    calc _ ≤ ‖c'‖ * ‖(k - k') * t‖ := norm_mul_le _ _
      _ ≤ 1 * (‖k - k'‖ * 1) := by
          apply mul_le_mul hc' _ (norm_nonneg _) zero_le_one
          exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ht (norm_nonneg _))
      _ = _ := by ring
  have a3 : ‖c' * (k' * (t - t'))‖ ≤ ‖t - t'‖ := by
    calc _ ≤ ‖c'‖ * ‖k' * (t - t')‖ := norm_mul_le _ _
      _ ≤ 1 * (1 * ‖t - t'‖) := by
          apply mul_le_mul hc' _ (norm_nonneg _) zero_le_one
          exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hk' (norm_nonneg _))
      _ = _ := by ring
  rw [e]
  calc _ ≤ ‖(c - c') * (k * t) + c' * ((k - k') * t)‖ + ‖c' * (k' * (t - t'))‖ := norm_add_le _ _
    _ ≤ _ := by linarith [norm_add_le ((c - c') * (k * t)) (c' * ((k - k') * t))]

/-- Theorem 94.16: a map that differs from the identity by at most `θ < 1` can be inverted with the factor `1/(1-θ)`. -/
theorem t94_16 {V : Type*} [NormedAddCommGroup V] (L : V → V) (θ : ℝ) (hθ : θ < 1) (h : ∀ x, ‖x - L x‖ ≤ θ * ‖x‖) (x : V) :
    ‖x‖ ≤ ‖L x‖ / (1 - θ) := by
  rw [le_div_iff₀ (by linarith)]
  have : ‖x‖ ≤ ‖x - L x‖ + ‖L x‖ := by
    calc ‖x‖ = ‖(x - L x) + L x‖ := by rw [sub_add_cancel]
      _ ≤ _ := norm_add_le _ _
  nlinarith [h x]

/-! ### Part VIII -/
/-- Proposition 96.6: systematic error of a tensor of order `n`. -/
theorem p96_6 {R : Type*} [NormedRing R] [NormOneClass R] (a b : R) (θ : ℝ) (hθ : 0 ≤ θ) (ha : ‖a‖ ≤ 1) (hb : ‖b - a‖ ≤ θ) (n : ℕ) :
    ‖b ^ n - a ^ n‖ ≤ (1 + θ) ^ n - 1 := by
  have hb1 : ‖b‖ ≤ 1 + θ := by
    calc ‖b‖ = ‖a + (b - a)‖ := by rw [add_sub_cancel]
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add ha hb)
  induction n with
  | zero => simp
  | succ n ih =>
    have e : b ^ (n + 1) - a ^ (n + 1) = (b ^ n - a ^ n) * b + a ^ n * (b - a) := by rw [pow_succ, pow_succ]; noncomm_ring
    have h1 : ‖(b ^ n - a ^ n) * b‖ ≤ ((1 + θ) ^ n - 1) * (1 + θ) :=
      (norm_mul_le _ _).trans (mul_le_mul ih hb1 (norm_nonneg _) ((norm_nonneg _).trans ih))
    have h2 : ‖a ^ n * (b - a)‖ ≤ 1 * θ :=
      (norm_mul_le _ _).trans (mul_le_mul ((norm_pow_le a n).trans (pow_le_one₀ (norm_nonneg _) ha)) hb (norm_nonneg _) zero_le_one)
    rw [e]
    calc _ ≤ _ := norm_add_le _ _
      _ ≤ ((1 + θ) ^ n - 1) * (1 + θ) + 1 * θ := add_le_add h1 h2
      _ = _ := by ring

/-- Theorem 97.4: two coupling strengths remove the disturbance of second order. -/
theorem t97_4 (g h c₀ c₁ : ℝ) (hd : h ^ 2 - g ^ 2 ≠ 0) :
    h ^ 2 / (h ^ 2 - g ^ 2) * (c₀ + c₁ * g ^ 2) - g ^ 2 / (h ^ 2 - g ^ 2) * (c₀ + c₁ * h ^ 2) = c₀ := by
  field_simp; ring

/-- Theorem 100.3: phase pulses of a projector multiply like numbers. -/
theorem t100_3 {R : Type*} [Ring R] [Algebra ℂ R] (n : R) (hn : n * n = n) (z w : ℂ) :
    (1 + (z - 1) • n) * (1 + (w - 1) • n) = 1 + (z * w - 1) • n := by
  have : (1 + (z - 1) • n) * (1 + (w - 1) • n) = 1 + (z - 1) • n + (w - 1) • n + ((z - 1) * (w - 1)) • (n * n) := by
    rw [add_mul, mul_add, mul_add, one_mul, one_mul, mul_one, smul_mul_smul_comm]; abel
  rw [this, hn, add_assoc, add_assoc, ← add_smul, ← add_smul]; congr 2; ring

/-- Theorem 103.1(c): the error of a transfer is bounded by the product of two residuals. -/
theorem t103_1 (e r r' s t : ℝ) (hr' : 0 ≤ r') (he : e ≤ r / s) (h : t ≤ r' * e) : t ≤ r * r' / s := by
  calc t ≤ r' * e := h
    _ ≤ r' * (r / s) := mul_le_mul_of_nonneg_left he hr'
    _ = _ := by ring

/-- Proposition 103.6: the reversal of the spin separates the odd part. -/
theorem p103_6 (even odd : ℝ) : ((even + odd) - (even - odd)) / ((even + odd) + (even - odd)) = odd / even := by
  have h1 : (even + odd) - (even - odd) = 2 * odd := by ring
  have h2 : (even + odd) + (even - odd) = 2 * even := by ring
  rw [h1, h2, mul_div_mul_left _ _ two_ne_zero]

/-- Proposition 104.16: range of two inexact couplers with a heater between them. -/
theorem p104_16 (a b c : ℝ) (hab : 0 ≤ a * b) (h1 : -1 ≤ c) (h2 : c ≤ 1) :
    (a - b) ^ 2 ≤ a ^ 2 + b ^ 2 + 2 * a * b * c ∧ a ^ 2 + b ^ 2 + 2 * a * b * c ≤ (a + b) ^ 2 := by
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left h1 hab, mul_le_mul_of_nonneg_left h2 hab]

/-- Proposition 104.17(a): amplification of the vacuum. -/
theorem p104_17 (A B : ℝ) (h : A ^ 2 - B ^ 2 = 1) : A ^ 2 + B ^ 2 = 1 + 2 * B ^ 2 := by linarith

/-- Proposition 104.19: the partner coordinates `R - Z R'` commute. -/
theorem p104_19 : (!![0, 1; -1, 0] : Matrix (Fin 2) (Fin 2) ℤ) + !![1, 0; 0, -1] * !![0, 1; -1, 0] * !![1, 0; 0, -1] = 0 := by
  decide

/-- Corollary 104.20: floor from the measured power. -/
theorem c104_20 (h P w f N : ℝ) (hw : 0 < w) (hP : P = w / 2 * f) (hN : h * f ≤ N) : 2 * h * P / w ≤ N := by
  have : 2 * h * P / w = h * f := by rw [hP]; field_simp
  rw [this]; exact hN

/-- Proposition 104.28: calibration of an unknown plasma. -/
theorem p104_28 {n : Type*} [Fintype n] [DecidableEq n] (T B E C D : Matrix n n ℂ) (hB : B * D = 1) (hC : C = T * B + E) :
    C * D - T = E * D := by
  rw [hC, Matrix.add_mul, Matrix.mul_assoc, hB, Matrix.mul_one]; abel

end QPAPER
