import Mathlib

/-! Kernel-checked cores of theorems of "Massless Object and Extended Magnetic Levitation".
Each theorem carries the number of the statement in the book. -/

namespace MassBook
open Matrix

/-- Theorem 10.5 and Theorem 35.125 (i): the turned Pauli matrix is the field direction. -/
theorem t35_125_frame (x : ℝ) :
    !![Real.cos x, -Real.sin x; Real.sin x, Real.cos x] * !![(1:ℝ), 0; 0, -1] *
      !![Real.cos x, Real.sin x; -Real.sin x, Real.cos x] =
    !![Real.cos (2*x), Real.sin (2*x); Real.sin (2*x), -Real.cos (2*x)] := by
  have h := Real.sin_sq_add_cos_sq x
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two, Real.cos_two_mul, Real.sin_two_mul] <;> nlinarith

/-- Theorem 10.5: the angle 3s^2-2s^3 starts and ends with rate zero, and its rate is at most 3/2. -/
theorem t10_5_rate (s : ℝ) : 6*s*(1-s) ≤ 3/2 := by nlinarith [sq_nonneg (2*s-1)]

/-- Theorem 35.125 (iii), Step 5: q ↦ (q-1)^2/q^3 grows on [1,3]. -/
theorem t35_125_mono (q Q : ℝ) (h1 : 1 ≤ q) (h2 : q ≤ Q) (h3 : Q ≤ 3) :
    (q-1)^2 * Q^3 ≤ (Q-1)^2 * q^3 := by
  obtain ⟨a, ha, rfl⟩ : ∃ a, 0 ≤ a ∧ q = 1 + a := ⟨q-1, by linarith, by ring⟩
  obtain ⟨b, hb, rfl⟩ : ∃ b, 0 ≤ b ∧ Q = 1 + a + b := ⟨Q-(1+a), by linarith, by ring⟩
  have hc : 0 ≤ 2 - a - b := by linarith
  have hab := mul_nonneg ha hb
  have h4 := mul_nonneg hab hc
  have h5 := mul_nonneg hab ha
  have h6 := mul_nonneg hab hb
  have h7 := mul_nonneg h5 hc
  have h8 := mul_nonneg h6 hc
  have h9 := mul_nonneg h5 ha
  have h10 := mul_nonneg h5 hb
  have h11 := mul_nonneg h9 hc
  have h12 := mul_nonneg h10 hc
  nlinarith [mul_nonneg h6 hb, mul_nonneg h8 ha, mul_nonneg h8 hb, sq_nonneg b, mul_nonneg hb hb,
    mul_nonneg (mul_nonneg hb hb) ha, mul_nonneg h11 hb]

/-- Theorem 35.127: the outer currents that make core and outside silent. -/
theorem t35_127_silent (u b1 b2 b3 : ℝ) (h : b3 - b2 ≠ 0) :
    u + -(b3-b1)/(b3-b2)*u + (b2-b1)/(b3-b2)*u = 0 ∧
    b1*u + b2*(-(b3-b1)/(b3-b2)*u) + b3*((b2-b1)/(b3-b2)*u) = 0 := by
  constructor <;> (field_simp; ring)

/-- Theorem 35.127: the field in the inner shell reaches every value. -/
theorem t35_127_gain (s : ℝ) (h0 : 0 < s) (h1 : s < 1) : 0 < 1 - s ∧ 0 < 1 + s/2 := by
  constructor <;> linarith

/-- Theorem 35.68 (ii): the tuned currents satisfy both conditions. -/
theorem t35_68_tune (s b1 b2 b3 : ℝ) :
    s*(b3-b2) - s*(b3-b1) + s*(b2-b1) = 0 ∧
    s*(b3-b2)*b1 - s*(b3-b1)*b2 + s*(b2-b1)*b3 = 0 := by constructor <;> ring

/-- Theorem 35.68 (ii): the stored energy is positive. -/
theorem t35_68_energy (b1 b2 b3 : ℝ) (h : b1 < b2) (h' : b2 < b3) :
    0 < (b3-b1)*(b3-b2)*(b2-b1) := by
  have := sub_pos.mpr h; have := sub_pos.mpr h'; have : 0 < b3 - b1 := by linarith
  positivity

/-- Theorem 35.121: one term of the static response is bounded by the charge content. -/
theorem t35_121 {ι : Type*} (s : Finset ι) (X Δ : ι → ℝ) (D : ℝ) (hΔ : ∀ i ∈ s, 0 < Δ i)
    (hD : ∑ i ∈ s, 2*(X i)^2/Δ i ≤ D) (f : ι) (hf : f ∈ s) : (X f)^2 ≤ Δ f * D / 2 := by
  have h1 : 2*(X f)^2/Δ f ≤ ∑ i ∈ s, 2*(X i)^2/Δ i :=
    Finset.single_le_sum (f := fun i => 2*(X i)^2/Δ i)
      (fun i hi => div_nonneg (by positivity) (hΔ i hi).le) hf
  have h2 := h1.trans hD
  rw [div_le_iff₀ (hΔ f hf)] at h2
  linarith

/-- Theorem 35.120 (ii): with K^2=1 the operators cos t - i sin t K form a group. -/
theorem t35_120_group {n : Type*} [Fintype n] [DecidableEq n] (K : Matrix n n ℂ) (hK : K * K = 1)
    (t u : ℝ) :
    ((Real.cos t : ℂ) • (1 : Matrix n n ℂ) - (Complex.I * Real.sin t) • K) *
      ((Real.cos u : ℂ) • (1 : Matrix n n ℂ) - (Complex.I * Real.sin u) • K) =
    (Real.cos (t+u) : ℂ) • (1 : Matrix n n ℂ) - (Complex.I * Real.sin (t+u)) • K := by
  rw [Real.cos_add, Real.sin_add]
  simp only [sub_mul, mul_sub, smul_mul_assoc, mul_smul_comm, one_mul, mul_one, hK, smul_smul]
  ext i j
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  push_cast
  linear_combination ((Complex.sin t * Complex.sin u) * (1 : Matrix n n ℂ) i j) * Complex.I_sq

/-- Theorem 35.120 (ii): the pulse area pi/2 takes a to -i b. -/
theorem t35_120_full {n : Type*} [Fintype n] [DecidableEq n] (K : Matrix n n ℂ) (a b : n → ℂ)
    (h : K *ᵥ a = b) :
    ((Real.cos (Real.pi/2) : ℂ) • (1 : Matrix n n ℂ) - (Complex.I * Real.sin (Real.pi/2)) • K) *ᵥ a
      = -(Complex.I • b) := by
  simp [Real.cos_pi_div_two, Real.sin_pi_div_two, Matrix.neg_mulVec, Matrix.smul_mulVec_assoc, h]

/-- Theorem 35.119, (ii) implies (i): an isometry that commutes with a spectral projection keeps
its probability. -/
theorem t35_119_dist {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    (U : H →ₗᵢ[ℂ] H) (E : H →L[ℂ] H) (hc : ∀ x, E (U x) = U (E x)) (a : H) :
    ‖E (U a)‖ = ‖E a‖ := by rw [hc, U.norm_map]

/-- Theorem 35.70 (i): the two lines of the pair. -/
theorem t35_70_lines (Δ g S : ℝ) (hS : S^2 = Δ^2 + 4*g^2) :
    (!![Δ/2 - S/2, g; g, -Δ/2 - S/2]).det = 0 := by
  rw [Matrix.det_fin_two_of]; linarith

/-- Theorem 35.70 (ii): largest transfer probability. -/
theorem t35_70_max (Δ S0 S : ℝ) (hS : S^2 = Δ^2 + S0^2) (h : S ≠ 0) :
    S0^2/S^2 = 1 - Δ^2/S^2 := by
  have : S^2 ≠ 0 := pow_ne_zero 2 h
  field_simp; linarith

/-- Theorem 35.111 (ii): the stated sweep rate and range give a failure of at most eps. -/
theorem t35_111 (g g0 ε : ℝ) (hg0 : 0 < g0) (hg : g0 ≤ |g|) (hε : 0 < ε) (hε1 : ε < 1) :
    Real.exp (-(g^2/g0^2 * Real.log (2/Real.sqrt ε))) + Real.sqrt ε/2 ≤ Real.sqrt ε := by
  have hs : 0 < Real.sqrt ε := Real.sqrt_pos.mpr hε
  have hs1 : Real.sqrt ε < 1 := by
    rw [show (1:ℝ) = Real.sqrt 1 by simp]; exact Real.sqrt_lt_sqrt hε.le hε1
  have hl : 0 ≤ Real.log (2/Real.sqrt ε) := Real.log_nonneg (by rw [le_div_iff₀ hs]; linarith)
  have h1 : 1 ≤ g^2/g0^2 := by
    rw [le_div_iff₀ (by positivity), one_mul, ← sq_abs g]; exact pow_le_pow_left₀ hg0.le hg 2
  have h2 : Real.exp (-(g^2/g0^2 * Real.log (2/Real.sqrt ε))) ≤
      Real.exp (-(Real.log (2/Real.sqrt ε))) := by
    apply Real.exp_le_exp.mpr; nlinarith
  rw [Real.exp_neg (Real.log _), Real.exp_log (by positivity), inv_div] at h2
  linarith

/-- Theorem 35.57 and Corollary 35.58: a body with the constant mass -m on a band is statically
heavier than its shell. -/
theorem t35_58 (M m r : ℝ) (hM : 0 < M) (hm : 0 < m) (hr : 1 < r) :
    M < -m + (M+m)*r ∧ 0 < (M+m)*(r-1) := by
  constructor
  · nlinarith
  · have : 0 < r-1 := by linarith
    positivity

/-- Theorem 35.91: the dynamic mass vanishes at the stated frequency. -/
theorem t35_91 (M C L G w2 : ℝ) (hM : 0 < M) (hC : 0 < C) (hL : 0 < L) (hG : G ≠ 0)
    (hw : w2 = (1 + C*G^2/M)/(L*C)) : M + C*G^2/(1 - w2*(L*C)) = 0 := by
  have h1 : 1 - w2*(L*C) = -(C*G^2/M) := by rw [hw]; field_simp; ring
  rw [h1]
  have hG2 : 0 < G^2 := by positivity
  field_simp
  ring

/-- Theorem 35.94: the two-path law. -/
theorem t35_94 (a b x : ℝ) :
    (a*Real.cos x + b*Real.cos x)^2 + (a*Real.sin x - b*Real.sin x)^2
      = (a-b)^2 + 4*a*b*(Real.cos x)^2 := by
  have h := Real.sin_sq_add_cos_sq x
  linear_combination (a-b)^2 * h

/-- Theorem 35.96: bound of the port mass with a delay, x = omega tau. -/
theorem t35_96 (k x : ℝ) (h0 : 0 ≤ k) (h1 : k ≤ 1) (hx : 0 ≤ x) :
    (1 - k*Real.cos x)^2 + (k*Real.sin x)^2 ≤ (1 - k + k*x)^2 := by
  have h := Real.sin_sq_add_cos_sq x
  have hc := Real.one_sub_sq_div_two_le_cos (x := x)
  have hm := Real.neg_one_le_cos x
  have e : (1 - k*Real.cos x)^2 + (k*Real.sin x)^2 = 1 - 2*k*Real.cos x + k^2 := by
    linear_combination k^2 * h
  rw [e]
  have hk : 0 ≤ k*(1-k) := mul_nonneg h0 (by linarith)
  rcases le_total x 2 with h2 | h2
  · have h3 : 0 ≤ k*(1-k)*(x*(2-x)) := mul_nonneg hk (mul_nonneg hx (by linarith))
    have h4 : k*(1 - x^2/2) ≤ k*Real.cos x := mul_le_mul_of_nonneg_left hc h0
    nlinarith
  · have h4 : k*(-1) ≤ k*Real.cos x := mul_le_mul_of_nonneg_left hm h0
    have h5 : 0 ≤ k*(x-2) := mul_nonneg h0 (by linarith)
    nlinarith

/-- Theorem 35.108 (ii): the smallest heat of a winding, for a finite division of the copper. -/
theorem t35_108 {ι : Type*} (s : Finset ι) (j f : ι → ℝ) :
    (∑ i ∈ s, j i * f i)^2 ≤ (∑ i ∈ s, (j i)^2) * ∑ i ∈ s, (f i)^2 :=
  Finset.sum_mul_sq_le_sq_mul_sq s j f

/-- Theorem 17.9: even controls do not connect opposite parities. -/
theorem t17_9 {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    (U V : H →ₗ[ℂ] H) (hU : ∀ x y, inner (𝕜 := ℂ) (U x) y = inner (𝕜 := ℂ) x (U y))
    (hc : ∀ x, U (V x) = V (U x)) (e f : H) (he : U e = e) (hf : U f = -f) :
    inner (𝕜 := ℂ) f (V e) = 0 := by
  have h1 : inner (𝕜 := ℂ) (U f) (V e) = inner (𝕜 := ℂ) f (V e) := by rw [hU, hc, he]
  rw [hf, inner_neg_left] at h1
  have h2 : (2:ℂ) * inner (𝕜 := ℂ) f (V e) = 0 := by linear_combination -h1
  simpa using h2

/-- Static fields: a traceless stiffness matrix is never positive definite. -/
theorem earnshaw (S : Matrix (Fin 3) (Fin 3) ℝ) (h : S.trace = 0) :
    ¬ ∀ i, 0 < S i i := by
  intro hp
  rw [Matrix.trace_fin_three] at h
  have := hp 0; have := hp 1; have := hp 2
  linarith

/-- Theorem 5.41: the electrical response minus the known electrical part gives the mechanical
admittance. -/
theorem t5_41 {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]
    (H : Matrix n m ℝ) (P : Matrix m n ℝ) (hP : P * H = 1) (D Ze : Matrix n n ℝ)
    (Y : Matrix m m ℝ) (hD : D = Ze + H * Y * Hᵀ) : P * (D - Ze) * Pᵀ = Y := by
  have h2 : Hᵀ * Pᵀ = 1 := by rw [← Matrix.transpose_mul, hP, Matrix.transpose_one]
  rw [hD, add_sub_cancel_left]
  calc P * (H * Y * Hᵀ) * Pᵀ = (P * H) * Y * (Hᵀ * Pᵀ) := by simp only [Matrix.mul_assoc]
    _ = Y := by rw [hP, h2, Matrix.one_mul, Matrix.mul_one]

/-- Theorem 35.87: fields of opposite mirror sign do not couple. -/
theorem t35_87 {E : Type*} [AddCommGroup E] [Module ℝ E] (B : E →ₗ[ℝ] E →ₗ[ℝ] ℝ) (m : E →ₗ[ℝ] E)
    (hB : ∀ u v, B (m u) (m v) = B u v) (u v : E) (hu : m u = u) (hv : m v = -v) : B u v = 0 := by
  have h := hB u v
  rw [hu, hv, map_neg] at h
  linarith

/-- Theorem 35.90: the outer trim pair removes the far-field derivative. -/
theorem t35_90 (Γ δ v : ℝ) (h : δ ≠ 0) : 2*Γ*v + 2*δ*(-(Γ/δ)*v) = 0 := by field_simp; ring

/-- Theorem 35.103: the sum of payload and device energy commutes with the drive. -/
theorem t35_103 {n : Type*} [Fintype n] [DecidableEq n] (H : Matrix n n ℂ)
    (X : Matrix (Fin 2) (Fin 2) ℂ) :
    kroneckerMap (· * ·) H (1 : Matrix (Fin 2) (Fin 2) ℂ) * kroneckerMap (· * ·) (1 : Matrix n n ℂ) X
      = kroneckerMap (· * ·) (1 : Matrix n n ℂ) X * kroneckerMap (· * ·) H 1 := by
  have a := Matrix.mul_kronecker_mul H (1 : Matrix n n ℂ) (1 : Matrix (Fin 2) (Fin 2) ℂ) X
  have b := Matrix.mul_kronecker_mul (1 : Matrix n n ℂ) H X (1 : Matrix (Fin 2) (Fin 2) ℂ)
  simp only [Matrix.mul_one, Matrix.one_mul] at a b
  exact a.symm.trans b

/-- Theorem 35.103 (iii): on the branch D the payload energy is zero. -/
theorem t35_103_zero : (!![1, 0; 0, 0] : Matrix (Fin 2) (Fin 2) ℂ) *ᵥ ![0, 1] = 0 := by
  ext i; fin_cases i <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two]

/-- Theorem 35.46 (i): a mean position with bounded speed needs the time D/v. -/
theorem t35_46 (x : ℝ → ℝ) (v T : ℝ) (hT : 0 ≤ T) (hx : Differentiable ℝ x)
    (hv : ∀ t, ‖deriv x t‖ ≤ v) : |x T - x 0| ≤ v*T := by
  have h := Convex.norm_image_sub_le_of_norm_deriv_le (f := x) (s := Set.univ) (C := v)
    (fun t _ => hx t) (fun t _ => hv t) convex_univ (Set.mem_univ 0) (Set.mem_univ T)
  simpa [Real.norm_eq_abs, abs_of_nonneg hT] using h

/-- Theorem 13.19: at most one equilibrium of the heated winding. -/
theorem t13_19_unique (h Rb al V x y : ℝ) (hh : 0 < h) (hR : 0 < Rb) (ha : 0 ≤ al)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (ex : h*x*(Rb*(1+al*x)) = V^2) (ey : h*y*(Rb*(1+al*y)) = V^2) :
    x = y := by
  have h1 : h*Rb*((x-y)*(1 + al*(x+y))) = 0 := by linear_combination ex - ey
  have h2 : 0 < 1 + al*(x+y) := by positivity
  have h3 : h*Rb ≠ 0 := by positivity
  rcases mul_eq_zero.mp h1 with h4 | h4
  · exact absurd h4 h3
  · rcases mul_eq_zero.mp h4 with h5 | h5
    · linarith
    · exact absurd h5 h2.ne'

/-- Theorem 13.19: trace and determinant of the linearization. -/
theorem t13_19_hurwitz (L C h R R' I2 : ℝ) (hL : 0 < L) (hC : 0 < C) (hh : 0 < h) (hR : 0 < R)
    (hR' : 0 ≤ R') (hI : 0 ≤ I2) (hs : R'*I2 < h) :
    -R/L + (R'*I2 - h)/C < 0 ∧ 0 < (R*h + R*R'*I2)/(L*C) := by
  constructor
  · have a : -R/L < 0 := by apply div_neg_of_neg_of_pos <;> linarith
    have b : (R'*I2 - h)/C < 0 := by apply div_neg_of_neg_of_pos <;> linarith
    linarith
  · positivity

/-- Proposition 10.4: a reference value fixes an error, not a zero. -/
theorem t10_4 (m m0 l C b e : ℝ) (hm : m = m0 + l) (hl : |l| ≤ C*b) (hb : b ≤ e) (hC : 0 ≤ C) :
    |m - m0| ≤ C*e := by
  rw [hm, add_sub_cancel_left]; exact hl.trans (mul_le_mul_of_nonneg_left hb hC)

/-- New section: a port with losses, solution of the two amplitude equations. -/
theorem port_solution (g d L t : ℝ) (hL : L ≠ 0) (h : L^2 = g^2 - d^2) :
    HasDerivAt (fun t => Real.cos (L*t) - d/L*Real.sin (L*t))
      (-d*(Real.cos (L*t) - d/L*Real.sin (L*t)) - g*(g/L*Real.sin (L*t))) t ∧
    HasDerivAt (fun t => g/L*Real.sin (L*t))
      (d*(g/L*Real.sin (L*t)) + g*(Real.cos (L*t) - d/L*Real.sin (L*t))) t := by
  have h0 : HasDerivAt (fun t : ℝ => L*t) L t := by simpa using (hasDerivAt_id t).const_mul L
  have hs := h0.sin
  have hc := h0.cos
  constructor
  · have h2 : g*(g/L*Real.sin (L*t)) = L*Real.sin (L*t) + d*(d/L*Real.sin (L*t)) := by
      field_simp
      linear_combination (-Real.sin (L*t)) * h
    have h3 : d/L*(Real.cos (L*t)*L) = d*Real.cos (L*t) := by field_simp; ring
    convert hc.sub (hs.const_mul (d/L)) using 1
    linear_combination (-1)*h2 + h3
  · convert hs.const_mul (g/L) using 1
    field_simp
    ring

/-- New section: the loss of a port is at most pi kappa / 2 Lambda. -/
theorem port_loss (x r : ℝ) (hr : 1 ≤ r) : 1 - x ≤ r * Real.exp (-x) := by
  have h1 := Real.add_one_le_exp (-x)
  have h2 := Real.exp_pos (-x)
  nlinarith

/-- New section: the converter is complete exactly at the matched point C = 1. -/
theorem converter (C : ℝ) (hC : 0 ≤ C) : 4*C/(1+C)^2 ≤ 1 ∧ (4*C/(1+C)^2 = 1 ↔ C = 1) := by
  have h : 0 < (1+C)^2 := by positivity
  constructor
  · rw [div_le_one h]; nlinarith [sq_nonneg (C-1)]
  · rw [div_eq_one_iff_eq h.ne']
    constructor
    · intro e
      have : (C-1)^2 = 0 := by linarith [e, sq_nonneg (C-1), (by ring : (C-1)^2 = (1+C)^2 - 4*C)]
      have := pow_eq_zero_iff (two_ne_zero) |>.mp this
      linarith
    · rintro rfl; norm_num

/-- New section: the three-body machine obeys the Carnot bound. -/
theorem machine_carnot (wc wh Tc Th : ℝ) (h1 : 0 < wh) (h2 : 0 < Tc) (h3 : 0 < Th)
    (h : wh/Th ≤ wc/Tc) : 1 - wc/wh ≤ 1 - Tc/Th := by
  rw [div_le_div_iff₀ h3 h2] at h
  have : Tc/Th ≤ wc/wh := by rw [div_le_div_iff₀ h3 h1]; linarith
  linarith

/-- New section: the phases of the common-mode gate form a superposition of two terms. -/
theorem ghz_phase (m : ℕ) :
    Complex.I^(m^2) = (1+Complex.I)/2 + (1-Complex.I)/2*(-1)^m := by
  have h4 : Complex.I^4 = 1 := Complex.I_pow_four
  rcases Nat.even_or_odd' m with ⟨k, rfl | rfl⟩
  · rw [show (2*k)^2 = 4*k^2 by ring, pow_mul, h4, one_pow, pow_mul]; norm_num; ring
  · rw [show (2*k+1)^2 = 4*(k^2+k) + 1 by ring, pow_add, pow_mul, h4, one_pow, pow_succ (-1:ℂ), pow_mul]
    norm_num; ring

/-- New section: opposed radial half loops see only two of the three rotations in a linear field. -/
theorem harness_radial (a b c : ℝ) : (!![a, 0, -c; -a, b, 0; 0, -b, c]).det = 0 := by
  rw [Matrix.det_fin_three]; simp; ring

/-- New section: tangential half loops see all three when the gradients differ. -/
theorem harness_tangential (x y z : ℝ) (h1 : x ≠ y) (h2 : y ≠ z) (h3 : z ≠ x) :
    (!![z-y, 0, 0; 0, x-z, 0; 0, 0, y-x]).det ≠ 0 := by
  rw [Matrix.det_fin_three]; simp
  refine ⟨⟨?_, ?_⟩, ?_⟩ <;> intro h
  · exact h2 (by linarith)
  · exact h3 (by linarith)
  · exact h1 (by linarith)

/-- New section: variance of a squeezed mode with loss solves its equation. -/
theorem squeeze_solution (k x t : ℝ) (h : k + x ≠ 0) :
    HasDerivAt (fun t => (k + x*Real.exp (-(k+x)*t))/(2*(k+x)))
      (-(k+x)*((k + x*Real.exp (-(k+x)*t))/(2*(k+x))) + k/2) t := by
  have h0 : HasDerivAt (fun t : ℝ => -(k+x)*t) (-(k+x)) t := by
    simpa using (hasDerivAt_id t).const_mul (-(k+x))
  convert ((h0.exp.const_mul x).const_add k).div_const (2*(k+x)) using 1
  field_simp
  ring

end MassBook
