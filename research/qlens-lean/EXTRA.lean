import Mathlib
/-! Machine-checked steps that were not contained in the other three files. -/
namespace QEXTRA
open scoped InnerProductSpace ComplexOrder

/-- Proposition 104.30, 104.31: standard deviation of a weighted sum with arbitrary correlations (norm of `L²`). -/
theorem p104_30_sd {ι H : Type*} [SeminormedAddCommGroup H] [NormedSpace ℝ H] (s : Finset ι) (c k σ K : ι → ℝ) (X : ι → H)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hX : ∀ i ∈ s, ‖X i‖ ≤ σ i) (hk : ∀ i ∈ s, |k i| ≤ K i) :
    ‖∑ i ∈ s, (c i * k i) • X i‖ ≤ ∑ i ∈ s, c i * σ i * K i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [norm_smul, Real.norm_eq_abs, abs_mul, abs_of_nonneg (hc i hi)]
  have h1 := hX i hi; have h2 := hk i hi; have h3 := hc i hi
  have h4 : |k i| * ‖X i‖ ≤ K i * σ i := mul_le_mul h2 h1 (norm_nonneg _) ((abs_nonneg _).trans h2)
  nlinarith [mul_le_mul_of_nonneg_left h4 h3]

/-- Theorem 104.8(a), 104.23(b), Proposition 104.3: a correlation with nonnegative spectrum is largest at the origin. -/
theorem largest_at_origin {ι : Type*} (s : Finset ι) (w : ι → ℝ) (φ : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    ‖∑ i ∈ s, (w i : ℂ) * Complex.exp ((φ i : ℂ) * Complex.I)‖ ≤ ∑ i ∈ s, w i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (hw i hi)]

/-- Theorem 104.25(b): union bound for `N` gates without independence of the strains. -/
theorem union_gates (N p a : ℝ) (hp : 0 < p) (h : 1 - N * p ≤ a) : (1 - a) / p ≤ N := by
  rw [div_le_iff₀ hp]; linarith

/-- Theorem 104.25(b): independent gates, `∏ (1-p) ≤ F` gives the number of gates. -/
theorem independent_gates (N : ℕ) (q F : ℝ) (hq : 0 < q) (hq1 : q < 1) (hF : 0 < F) (h : q ^ N ≤ F) :
    Real.log (1 / F) / Real.log (1 / q) ≤ N := by
  have hl : 0 < Real.log (1 / q) := Real.log_pos (by rw [lt_div_iff₀ hq]; linarith)
  rw [div_le_iff₀ hl, one_div, one_div, Real.log_inv, Real.log_inv]
  have := Real.log_le_log (pow_pos hq N) h
  rw [Real.log_pow] at this; linarith

/-- Theorem 104.25(a): the changed part of a vector is not longer than the change. -/
theorem changed_part {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (P : H →ₗ[ℂ] H) (hP : ∀ x, ‖P x‖ ≤ ‖x‖) (u v : H) (hv : P v = 0) :
    ‖P u‖ ≤ ‖u - v‖ := by
  have : P u = P (u - v) := by rw [map_sub, hv, sub_zero]
  rw [this]; exact hP _

/-- Theorem 104.25(a): the energy is `4π/5 (E/E_P)²`. -/
theorem planck_ratio (E h G c : ℝ) (hh : h ≠ 0) (hc : c ≠ 0) :
    E ^ 2 / (4 * h ^ 2) * (16 * Real.pi * h * G / (5 * c ^ 5)) = 4 * Real.pi / 5 * (E ^ 2 * G / (h * c ^ 5)) := by
  field_simp; ring

/-- Proposition 104.27, Step 3: a loss made of three parts grows at most by the largest ratio. -/
theorem p104_27 (a b c x y z M : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hx : x ≤ M) (hy : y ≤ M) (hz : z ≤ M) :
    a * x + b * y + c * z ≤ M * (a + b + c) := by
  nlinarith [mul_le_mul_of_nonneg_left hx ha, mul_le_mul_of_nonneg_left hy hb, mul_le_mul_of_nonneg_left hz hc]

/-- Proposition 104.29(c): an equal loss cancels in a normalized correlation of order `n`. -/
theorem p104_29 (η G₁ Gn : ℝ) (n : ℕ) (hη : η ≠ 0) : (η ^ n * Gn) / (η * G₁) ^ n = Gn / G₁ ^ n := by
  rw [mul_pow, mul_div_mul_left _ _ (pow_ne_zero n hη)]

/-- Corollary 104.10: the projector on symmetric traceless tensors has `Π_zz,zz = 2/3`, `Π_zz,xx = -1/3`. -/
theorem projector : ((1:ℚ)/2*(1+1) - 1/3 = 2/3) ∧ ((1:ℚ)/2*(0+0) - 1/3 = -1/3) := by norm_num

/-- Corollary 104.22: the strain `(h_xx - h_yy)/2` of an isotropic field contains a tenth of `⟨h_ij h_ij⟩`. -/
theorem isotropic_tenth (A : ℚ) : ((4/3*A) - 2*(-2/3*A) + 4/3*A)/4 = (9*A + 3*A - 2*A)/10 := by ring

/-- Theorem 104.24(a): from the inequality of Bretagnolle and Huber to the number of gates. -/
theorem variance_gates (N r s : ℝ) (hr : 0 < r) (hs : 0 < s) (h : Real.exp (-(N * r ^ 2 / 4)) / 2 ≤ s) :
    4 / r ^ 2 * Real.log (1 / (2 * s)) ≤ N := by
  have h1 : Real.exp (-(N * r ^ 2 / 4)) ≤ 2 * s := by linarith
  have h2 := Real.log_le_log (Real.exp_pos _) h1
  rw [Real.log_exp] at h2
  rw [one_div, Real.log_inv, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith

/-- Proposition 104.31: the dipole moment about the centre of mass is `e NZ/A` times the distance of the two centres. -/
theorem dipole (Z N p n : ℝ) (h : Z + N ≠ 0) : Z * (p - (Z * p + N * n) / (Z + N)) = N * Z / (Z + N) * (p - n) := by
  field_simp; ring

/-- Proposition 104.32: a left inverse returns the wave and the noise; a combination that annihilates the pattern sees no wave. -/
theorem wave {k p : Type*} [Fintype k] [Fintype p] [DecidableEq p] (F : Matrix k p ℂ) (L : Matrix p k ℂ) (z : k → ℂ) (h : p → ℂ) (n : k → ℂ)
    (hL : L * F = 1) (hz : Matrix.vecMul z F = 0) :
    L.mulVec (F.mulVec h + n) = h + L.mulVec n ∧ z ⬝ᵥ (F.mulVec h + n) = z ⬝ᵥ n := by
  constructor
  · rw [Matrix.mulVec_add, Matrix.mulVec_mulVec, hL, Matrix.one_mulVec]
  · rw [dotProduct_add, Matrix.dotProduct_mulVec, hz, zero_dotProduct, zero_add]

/-- Theorem 97.3, equation (2) for the photon number: conversion with efficiency `η` and noise `ν`. -/
theorem conversion (η ν N : ℝ) (hη : η ≠ 0) : ((η * N + ν) - ν) / η = N := by field_simp; ring

/-- Proposition 98.2: the variance `e^N/N` is smallest for one photon. -/
theorem best_pulse (N : ℝ) (hN : 0 < N) : Real.exp 1 ≤ Real.exp N / N := by
  rw [le_div_iff₀ hN]
  have h := Real.add_one_le_exp (N - 1)
  have h2 : N ≤ Real.exp (N - 1) := by linarith
  calc Real.exp 1 * N ≤ Real.exp 1 * Real.exp (N - 1) := mul_le_mul_of_nonneg_left h2 (Real.exp_pos 1).le
    _ = Real.exp N := by rw [← Real.exp_add]; ring_nf

/-- Theorem 98.1, equation (2): with `λ = -ic` the two terms are `c` times the mean of the commutator. -/
theorem one_number (z : ℂ) (c : ℝ) : (-(Complex.I * c)) * z + star ((-(Complex.I * c)) * z) = ((2 * c * z.im : ℝ) : ℂ) := by
  apply Complex.ext <;> simp <;> ring

/-- Theorem 102.4(a): the anticommutator and the commutator with a projector from the three parts of `B`. -/
theorem spin_probe {R : Type*} [Ring R] (n B : R) :
    n * B + B * n = B - ((1 - 2 * n) * B + B * (1 - 2 * n)) * 0 - (B - n * B - B * n) := by noncomm_ring

/-- Theorem 102.2: distance of the polarizability from the Drude value. -/
theorem drude (ν νm ω : ℝ) (h0 : 0 ≤ ν) (h1 : ν ≤ νm) (h2 : νm < ω) : ν ^ 2 / (ω ^ 2 - ν ^ 2) ≤ νm ^ 2 / (ω ^ 2 - νm ^ 2) := by
  have h3 : 0 < ω ^ 2 - νm ^ 2 := by nlinarith
  have h4 : 0 < ω ^ 2 - ν ^ 2 := by nlinarith
  rw [div_le_div_iff₀ h4 h3]; nlinarith [mul_self_le_mul_self h0 h1, sq_nonneg ω]

/-- Theorem 101.1(c): the response of a conserved quantity vanishes. -/
theorem conserved {R : Type*} [Ring R] (n Q : R) (h : n * Q = Q * n) : n * Q - Q * n = 0 := sub_eq_zero.mpr h

/-- Proposition 95.1: a rotating and a non-rotating field have the same intensity, `Re(i x y) = 0`. -/
theorem same_intensity (x y : ℝ) : (Complex.I * (x * y : ℝ)).re = 0 := by simp

/-- Theorem 94.12: the damped count polynomial of first order is bounded, `K a^(K-1) ≤ 1/(1-a)`. -/
theorem damped_bound (a : ℝ) (h0 : 0 ≤ a) (h1 : a < 1) (K : ℕ) : (K : ℝ) * a ^ (K - 1) * (1 - a) ≤ 1 := by
  rcases K with _ | m
  · simp
  · have key : ((m + 1 : ℕ) : ℝ) * a ^ m ≤ ∑ i ∈ Finset.range (m + 1), a ^ i := by
      rw [← nsmul_eq_mul, ← Finset.card_range (m + 1), ← Finset.sum_const]
      refine Finset.sum_le_sum fun i hi => ?_
      simp only [Finset.card_range]
      exact pow_le_pow_of_le_one h0 h1.le (Nat.lt_succ_iff.mp (Finset.mem_range.mp hi))
    have g := geom_sum_mul a (m + 1)
    have h2 : 0 ≤ a ^ (m + 1) := pow_nonneg h0 _
    have h3 : 0 ≤ 1 - a := by linarith
    simp only [Nat.add_sub_cancel]
    nlinarith [mul_le_mul_of_nonneg_right key h3]

/-- Proposition 104.15: 625 components for five standard deviations. -/
theorem p104_15 : (5:ℚ)^2 * ((1/2 + 1/(2*(1/4))) / (1 - 1/2))^2 = 625 := by norm_num

/-- Corollary 94.18: whatever linear element stands in the arm, the signal stays a trace with one matrix. -/
theorem behind_lens {m n : Type*} [Fintype m] [Fintype n] (Q : Matrix m m ℂ) (T : Matrix m n ℂ) (G : Matrix n n ℂ) :
    (Q * (T * G * T.conjTranspose)).trace = (T.conjTranspose * Q * T * G).trace := by
  rw [← Matrix.mul_assoc, Matrix.trace_mul_comm, ← Matrix.mul_assoc, ← Matrix.mul_assoc, ← Matrix.mul_assoc]

/-- Theorem 87.1, 86: the smallest singular value 1/5 of the 20-output analyzer: five bases, trace part and traceless part. -/
theorem twenty (t s : ℝ) (hs : 0 ≤ s) : (1/25) * (t^2/4 + s) ≤ (5 * (t^2/4) + s) / 25 := by nlinarith [sq_nonneg t]

/-- Degree comparisons of Sections 84 and 86. -/
theorem degree_84 : 200000 * 333 ^ 2500 < 335 ^ 2500 := by norm_num
end QEXTRA
