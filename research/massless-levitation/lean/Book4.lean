import Mathlib

namespace MassBook
open Matrix

/-- Theorems 17.21 and 20.6: the null identity of a vacuum field at one point (scaled units). -/
theorem t17_21 (e1 e2 e3 b1 b2 b3 : ℝ) :
    ((e1^2+e2^2+e3^2 + (b1^2+b2^2+b3^2))/2)^2
      - ((e2*b3-e3*b2)^2 + (e3*b1-e1*b3)^2 + (e1*b2-e2*b1)^2)
    = ((e1^2+e2^2+e3^2) - (b1^2+b2^2+b3^2))^2/4 + (e1*b1+e2*b2+e3*b3)^2 := by ring

/-- Theorem 20.6: energy density equals momentum flux exactly for null fields. -/
theorem t20_6 (d p u S : ℝ) (h : u^2 - S^2 = d^2/4 + p^2) : u^2 = S^2 ↔ d = 0 ∧ p = 0 := by
  constructor
  · intro e
    have h1 : d^2/4 + p^2 = 0 := by linarith
    have h2 := sq_nonneg d
    have h3 := sq_nonneg p
    exact ⟨pow_eq_zero_iff two_ne_zero |>.mp (by linarith), pow_eq_zero_iff two_ne_zero |>.mp (by linarith)⟩
  · rintro ⟨rfl, rfl⟩; linarith

/-- Theorem 17.26: four quadrature pulses with zero signed area give a complete exchange. -/
theorem t17_26 {R : Type*} [Ring R] [Algebra ℂ R] (X Y : R) (hX : X*X = 1) (hY : Y*Y = 1)
    (hXY : Y*X = -(X*Y)) (c s : ℂ) (h1 : c^2 = 1/2) (h2 : s^2 = 1/2) (h3 : c*s = 1/2) :
    (algebraMap ℂ R c - algebraMap ℂ R (Complex.I*s) * X) * (algebraMap ℂ R (-Complex.I) * Y) *
      ((algebraMap ℂ R c + algebraMap ℂ R (Complex.I*s) * X) * (algebraMap ℂ R Complex.I * Y))
    = algebraMap ℂ R (-Complex.I) * X := by
  have hm : Y * X * Y = -X := by rw [hXY, neg_mul, mul_assoc, hY, mul_one]
  simp only [← Algebra.smul_def, Algebra.algebraMap_eq_smul_one]
  simp only [sub_mul, add_mul, mul_add, mul_sub, smul_mul_assoc, mul_smul_comm, one_mul, mul_one,
    smul_smul, ← mul_assoc]
  have a1 : Y * Y = 1 := hY
  have a2 : X * Y * Y = X := by rw [mul_assoc, hY, mul_one]
  have a3 : X * Y * X * Y = -1 := by rw [mul_assoc X Y X, mul_assoc X (Y*X) Y, hm, mul_neg, hX]
  rw [a1, a2, hm, a3]
  have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
  simp only [smul_neg, ← sub_eq_add_neg]
  have k1 : ∀ z w : ℂ, z • (1:R) + w • X = z • (1:R) + w • X := fun _ _ => rfl
  module_nf
  simp only [Complex.I_sq]
  ring_nf
  simp only [h1, h2, h3, Complex.I_sq]
  ring_nf
  try simp

/-- Theorem 17.13: the energy splits into that of the flux representer and the rest. -/
theorem t17_13 {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (B B0 : H)
    (h : inner (𝕜 := ℝ) B0 (B - B0) = 0) : ‖B‖^2 = ‖B0‖^2 + ‖B - B0‖^2 := by
  have := norm_add_sq_real B0 (B - B0)
  rw [h, add_sub_cancel] at this
  linarith

/-- Theorem 17.27: errors of two unitary segments add. -/
theorem t17_27 {R : Type*} [NormedRing R] (A1 A2 B1 B2 : R) (hA : ‖A1‖ ≤ 1) (hB : ‖B2‖ ≤ 1) :
    ‖A1*A2 - B1*B2‖ ≤ ‖A1 - B1‖ + ‖A2 - B2‖ := by
  have e : A1*A2 - B1*B2 = A1*(A2 - B2) + (A1 - B1)*B2 := by noncomm_ring
  rw [e]
  have h1 := norm_mul_le A1 (A2 - B2)
  have h2 := norm_mul_le (A1 - B1) B2
  have h3 := norm_add_le (A1*(A2 - B2)) ((A1 - B1)*B2)
  nlinarith [norm_nonneg (A2 - B2), norm_nonneg (A1 - B1)]

/-- Corollary 17.35: mixed directions of a positive metric. -/
theorem t17_35 {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (u v : H) :
    ‖inner (𝕜 := ℂ) u v‖ ≤ ‖u‖ * ‖v‖ := norm_inner_le_norm u v

/-- Theorem 17.41: a small residual and bounded curvature bound the force. -/
theorem t17_41 (r a h L : ℝ) (hh : 0 < h) (h1 : 0 ≤ r + h*a + L*h^2/2) (h2 : 0 ≤ r - h*a + L*h^2/2) :
    |a| ≤ r/h + L*h/2 := by
  have e : r/h + L*h/2 = (r + L*h^2/2)/h := by field_simp; ring
  rw [e, le_div_iff₀ hh, abs_mul_comm_aux a h hh]
  rw [abs_le]; constructor <;> linarith
where
  abs_mul_comm_aux (a h : ℝ) (hh : 0 < h) : |a| * h = |h*a| := by
    rw [abs_mul, abs_of_pos hh, mul_comm]

/-- Theorem 17.11: a drive of one character cannot tell the null points of an orbit apart. -/
theorem t17_11 {V W : Type*} [AddCommGroup V] [Module ℂ V] [AddCommGroup W] [Module ℂ W]
    (C C' : V →ₗ[ℂ] W) (D : W →ₗ[ℂ] W) (U : V →ₗ[ℂ] V) (χ : ℂ) (hχ : χ ≠ 0) (i : V)
    (he : ∀ x, C' (U x) = D (C x)) (hU : U i = χ • i) (h0 : C i = 0) : C' i = 0 := by
  have h := he i
  rw [hU, map_smul, h0, map_zero] at h
  exact (smul_eq_zero.mp h).resolve_left hχ

/-- Corollary 20.153: zero of the one-mode port and its positive energy. -/
theorem t20_153 (k M m w2 A : ℝ) (hk : 0 < k) (hM : 0 < M) (hm : 0 < m) (hA : A ≠ 0)
    (hw : w2 = k*(M+m)/(M*m)) :
    M + m*k/(k - m*w2) = 0 ∧ 0 < k*(M+m)^2/(2*m^2)*A^2 := by
  constructor
  · have h : k - m*w2 = -(k*m/M) := by rw [hw]; field_simp; ring
    rw [h]; field_simp; ring
  · have : 0 < A^2 := by positivity
    positivity

/-- Theorem 5.55: a remnant is massless exactly at one energy. -/
theorem t5_55 (U W p : ℝ) (hp : 0 ≤ p) (hU : W ≤ U) : (U-W)^2 - p^2 = 0 ↔ U = W + p := by
  constructor
  · intro h
    have h1 : (U-W-p)*(U-W+p) = 0 := by linear_combination h
    rcases mul_eq_zero.mp h1 with h2 | h2
    · linarith
    · linarith
  · rintro rfl; ring

/-- Lemma 15.25: the two forms of the toroidal resistance, and its bound. -/
theorem t15_25 (R w : ℝ) (hw : 0 < w) (h : w < R) :
    (R + Real.sqrt (R^2-w^2))/w^2 = 1/(R - Real.sqrt (R^2-w^2)) ∧
    (R + Real.sqrt (R^2-w^2))/w^2 < 2*R/w^2 := by
  have h0 : 0 ≤ R^2 - w^2 := by nlinarith
  have hs := Real.sq_sqrt h0
  have hs0 := Real.sqrt_nonneg (R^2-w^2)
  have hlt : Real.sqrt (R^2-w^2) < R := by
    rw [Real.sqrt_lt' (by linarith)]; nlinarith
  have hd : R - Real.sqrt (R^2-w^2) ≠ 0 := by linarith
  constructor
  · rw [div_eq_div_iff (by positivity) hd]; nlinarith
  · apply div_lt_div_of_pos_right _ (by positivity); linarith

/-- Corollary 22.5: least Ohmic power for a given linear response. -/
theorem t22_5 {ι : Type*} (s : Finset ι) (l r I : ι → ℝ) (hr : ∀ i ∈ s, 0 < r i) :
    (∑ i ∈ s, l i * I i)^2 ≤ (∑ i ∈ s, (l i)^2 / r i) * ∑ i ∈ s, r i * (I i)^2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => l i / Real.sqrt (r i))
    (fun i => Real.sqrt (r i) * I i)
  have a : ∑ i ∈ s, l i / Real.sqrt (r i) * (Real.sqrt (r i) * I i) = ∑ i ∈ s, l i * I i := by
    apply Finset.sum_congr rfl; intro i hi
    have : Real.sqrt (r i) ≠ 0 := (Real.sqrt_pos.mpr (hr i hi)).ne'
    field_simp
  have b : ∑ i ∈ s, (l i / Real.sqrt (r i))^2 = ∑ i ∈ s, (l i)^2 / r i := by
    apply Finset.sum_congr rfl; intro i hi
    rw [div_pow, Real.sq_sqrt (hr i hi).le]
  have c : ∑ i ∈ s, (Real.sqrt (r i) * I i)^2 = ∑ i ∈ s, r i * (I i)^2 := by
    apply Finset.sum_congr rfl; intro i hi
    rw [mul_pow, Real.sq_sqrt (hr i hi).le]
  rw [a, b, c] at h; exact h

/-- Theorem 24.5: energy above the zero-mass sector bounds the lost fidelity. -/
theorem t24_5 {ι : Type*} (s : Finset ι) (p E : ι → ℝ) (Δ : ℝ) (hΔ : 0 < Δ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hE : ∀ i ∈ s, Δ ≤ E i) :
    ∑ i ∈ s, p i ≤ (∑ i ∈ s, p i * E i)/Δ := by
  rw [le_div_iff₀ hΔ, Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hE i hi) (hp i hi)

/-- Theorem 24.8: an error of norm delta costs at most delta squared in fidelity. -/
theorem t24_8 {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (u v : H) (hu : ‖u‖ = 1)
    (hv : ‖v‖ = 1) : 1 - ‖inner (𝕜 := ℂ) u v‖^2 ≤ ‖u - v‖^2 := by
  have h := @norm_sub_sq ℂ H _ _ _ u v
  rw [hu, hv] at h
  have h1 : RCLike.re (inner (𝕜 := ℂ) u v) ≤ ‖inner (𝕜 := ℂ) u v‖ := RCLike.re_le_norm _
  have h2 : ‖inner (𝕜 := ℂ) u v‖ ≤ 1 := by simpa [hu, hv] using norm_inner_le_norm (𝕜 := ℂ) u v
  have h3 := norm_nonneg (inner (𝕜 := ℂ) u v)
  nlinarith

/-- Theorem 24.12: exponential lower bound of the retained fidelity. -/
theorem t24_12 (F : ℝ → ℝ) (Γ t : ℝ) (ht : 0 ≤ t) (hF : Differentiable ℝ F)
    (h : ∀ s, -Γ * F s ≤ deriv F s) : Real.exp (-Γ*t) * F 0 ≤ F t := by
  have hd : ∀ s, HasDerivAt (fun s => Real.exp (Γ*s) * F s)
      (Real.exp (Γ*s)*Γ * F s + Real.exp (Γ*s) * deriv F s) s := by
    intro s
    have h0 : HasDerivAt (fun s : ℝ => Γ*s) Γ s := by simpa using (hasDerivAt_id s).const_mul Γ
    exact h0.exp.mul (hF s).hasDerivAt
  have hm : Monotone (fun s => Real.exp (Γ*s) * F s) := by
    apply monotone_of_deriv_nonneg (fun s => (hd s).differentiableAt)
    intro s
    rw [(hd s).deriv]
    have := Real.exp_pos (Γ*s)
    nlinarith [h s, mul_nonneg this.le (sub_nonneg.mpr (h s))]
  have h1 := hm ht
  simp only [mul_zero, Real.exp_zero, one_mul] at h1
  have h2 := mul_le_mul_of_nonneg_left h1 (Real.exp_pos (-Γ*t)).le
  rw [← mul_assoc, ← Real.exp_add, show -Γ*t + Γ*t = 0 by ring, Real.exp_zero, one_mul] at h2
  exact h2

/-- Corollary 24.13: retention time for a required fidelity. -/
theorem t24_13 (F0 Fm Γ t : ℝ) (h0 : 0 < F0) (hm : 0 < Fm) (hΓ : 0 < Γ)
    (ht : t ≤ Real.log (F0/Fm)/Γ) : Fm ≤ Real.exp (-Γ*t) * F0 := by
  rw [le_div_iff₀ hΓ] at ht
  have h1 : Real.exp (-(Real.log (F0/Fm))) ≤ Real.exp (-Γ*t) := Real.exp_le_exp.mpr (by linarith)
  rw [Real.exp_neg, Real.exp_log (by positivity), inv_div] at h1
  calc Fm = Fm/F0*F0 := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_right h1 h0.le

/-- Proposition 25.21: the ratio of two exchange signals fixes the angle. -/
theorem t25_21 (x A : ℝ) (hA : A ≠ 0) (hx : Real.sin x ≠ 0) :
    A*(Real.sin (2*x))^2 / (A*(Real.sin x)^2) = 4*(Real.cos x)^2 := by
  rw [Real.sin_two_mul]; field_simp; ring

/-- Theorem 25.30: without a monopole some direction has a strictly negative value. -/
theorem t25_30 (U S1 S2 S3 : ℝ) (h : S1 + S2 + S3 = U) :
    -(U+S1) ≤ -4*U/3 ∨ -(U+S2) ≤ -4*U/3 ∨ -(U+S3) ≤ -4*U/3 := by
  by_contra hc
  push_neg at hc
  obtain ⟨a, b, c⟩ := hc
  linarith

/-- Proposition 25.31: energy of three windings at phase steps of sixty degrees. -/
theorem t25_31 (x y : ℝ) :
    (x*Real.cos 0 - y*Real.sin 0)^2 + (x*Real.cos (Real.pi/3) - y*Real.sin (Real.pi/3))^2
      + (x*Real.cos (Real.pi - Real.pi/3) - y*Real.sin (Real.pi - Real.pi/3))^2
      = 3/2*(x^2+y^2) := by
  have h := Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)
  rw [Real.cos_pi_sub, Real.sin_pi_sub, Real.cos_pi_div_three, Real.sin_pi_div_three, Real.cos_zero,
    Real.sin_zero]
  linear_combination (y^2/2) * h

/-- Theorem 25.5: a passive map cannot raise all addresses above the least singular value. -/
theorem t25_5 {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W]
    [NormedSpace ℂ W] (B : W →L[ℂ] V) (N : V →L[ℂ] W) (g : ℝ) (hg : 0 ≤ g) (hB : ‖B‖ ≤ 1)
    (h : ∀ v, B (N v) = (g:ℂ) • v) (v : V) : g*‖v‖ ≤ ‖N v‖ := by
  have h1 := B.le_opNorm (N v)
  rw [h v, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hg] at h1
  nlinarith [norm_nonneg (N v)]

/-- Theorem 1.1: inverse of the dressed mass matrix. -/
theorem t1_1 {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]
    (K Ki C Ci : Matrix n n ℝ) (H : Matrix n m ℝ) (hC : C = K + H * Hᵀ) (h1 : K * Ki = 1)
    (h2 : Ci * C = 1) : (1 - Hᵀ * Ci * H) * (1 + Hᵀ * Ki * H) = 1 := by
  have e : H * Hᵀ = C - K := by rw [hC, add_sub_cancel_left]
  have k : Ci * (H * Hᵀ) * Ki = Ki - Ci := by
    rw [e, Matrix.mul_sub, Matrix.sub_mul, h2, Matrix.one_mul, Matrix.mul_assoc, h1, Matrix.mul_one]
  have l : Hᵀ * Ci * H * (Hᵀ * Ki * H) = Hᵀ * Ki * H - Hᵀ * Ci * H := by
    calc Hᵀ * Ci * H * (Hᵀ * Ki * H) = Hᵀ * (Ci * (H * Hᵀ) * Ki) * H := by
          simp only [Matrix.mul_assoc]
      _ = _ := by rw [k, Matrix.mul_sub, Matrix.sub_mul]
  rw [Matrix.sub_mul, Matrix.one_mul, Matrix.mul_add, Matrix.mul_one, l]
  abel

/-- Theorem 35.120 (i): the angle that a drive of bounded strength can cover. -/
theorem t35_120_speed (θ φ : ℝ → ℝ) (σ T : ℝ) (hT : 0 ≤ T) (hθ : Differentiable ℝ θ)
    (hφ : Differentiable ℝ φ) (h : ∀ t, deriv θ t ≤ σ * deriv φ t) :
    θ T - θ 0 ≤ σ * (φ T - φ 0) := by
  have hm : Monotone (fun t => σ * φ t - θ t) := by
    apply monotone_of_deriv_nonneg ((hφ.const_mul σ).sub hθ)
    intro t
    rw [deriv_sub ((hφ t).const_mul σ) (hθ t), deriv_const_mul _ (hφ t)]
    linarith [h t]
  have := hm hT
  simp only at this
  linarith

end MassBook
