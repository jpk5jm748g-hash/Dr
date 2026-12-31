import Mathlib

namespace MassBook
open Matrix

/-- Corollary 2.4: invariant mass of a remnant after an outgoing causal four-vector. -/
theorem t2_4 (E0 Eo p : ℝ) (hp : |p| ≤ Eo) : E0^2 - 2*E0*Eo ≤ (E0-Eo)^2 - p^2 := by
  have h : p^2 ≤ Eo^2 := by rw [← sq_abs p]; exact pow_le_pow_left₀ (abs_nonneg p) hp 2
  nlinarith

/-- Theorem 2.28: a null direction of the lower block that couples gives a negative direction. -/
theorem t2_28 (a b : ℝ) (hb : b ≠ 0) : (!![a, b; b, 0]).det < 0 := by
  rw [Matrix.det_fin_two_of]; nlinarith [sq_pos_of_ne_zero hb]

/-- Lemma 7.120: the transmission never exceeds one. -/
theorem t7_120 (D ga gb : ℝ) (h : 0 < ga + gb) :
    ga*gb/(D^2 + (ga+gb)^2/4) ≤ 1 := by
  rw [div_le_one (by positivity)]; nlinarith [sq_nonneg (ga-gb), sq_nonneg D]

/-- Theorem 7.272: at the pole with equal widths the transmission is one. -/
theorem t7_272 (G : ℝ) (h : 0 < G) : G*G/(0^2 + (G+G)^2/4) = 1 := by
  rw [div_eq_one_iff_eq (by positivity)]; ring

/-- Lemma 7.62: the symmetric traceless tensors that are invariant under the signed rotation. -/
theorem t7_62 (Q : Matrix (Fin 3) (Fin 3) ℝ) (hs : Qᵀ = Q) (ht : Q.trace = 0)
    (h : !![0, 1, 0; 0, 0, 1; -1, 0, 0] * Q * (!![0, 1, 0; 0, 0, 1; -1, 0, 0])ᵀ = Q) :
    Q = Q 0 1 • !![0, 1, -1; 1, 0, 1; -1, 1, 0] := by
  rw [Matrix.trace_fin_three] at ht
  have s01 := congrFun (congrFun hs 0) 1
  have s02 := congrFun (congrFun hs 0) 2
  have s12 := congrFun (congrFun hs 1) 2
  have h00 := congrFun (congrFun h 0) 0
  have h01 := congrFun (congrFun h 0) 1
  have h02 := congrFun (congrFun h 0) 2
  have h11 := congrFun (congrFun h 1) 1
  have h12 := congrFun (congrFun h 1) 2
  simp [Matrix.mul_apply, Fin.sum_univ_three, Matrix.vecMul, Matrix.mulVec, dotProduct,
    Matrix.transpose_apply, Matrix.vecHead, Matrix.vecTail] at h00 h01 h02 h11 h12 s01 s02 s12
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.smul_apply] <;> linarith

/-- Lemma 7.108 and Corollary 7.109: the inverse operation restores every record. -/
theorem t7_109 {n : Type*} [Fintype n] [DecidableEq n] (U ρ : Matrix n n ℂ) (h : Uᴴ * U = 1) :
    Uᴴ * (U * ρ * Uᴴ) * U = ρ := by
  calc Uᴴ * (U * ρ * Uᴴ) * U = (Uᴴ * U) * ρ * (Uᴴ * U) := by simp only [Matrix.mul_assoc]
    _ = ρ := by rw [h, Matrix.one_mul, Matrix.mul_one]

/-- Proposition 1.13: different Hamiltonians with equal moments in one state. -/
theorem t1_13 (x : ℝ) (k : ℕ) : ((!![2, 0; 0, x] : Matrix (Fin 2) (Fin 2) ℝ) ^ k) *ᵥ ![1, 0] = ![2^k, 0] := by
  induction k with
  | zero => ext i; fin_cases i <;> simp
  | succ k ih =>
    rw [pow_succ', ← Matrix.mulVec_mulVec, ih]
    ext i; fin_cases i <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two, pow_succ'] 

/-- Proposition 5.18: current that a small port mass requires. -/
theorem t5_18 {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W]
    [NormedSpace ℝ W] (HT : W →L[ℝ] V) (h w m eta : ℝ) (hh : ‖HT‖ ≤ h) (hh0 : 0 < h)
    (I : W) (x Mx Px : V) (e : HT I = w^2 • (Px - Mx)) (hM : m*‖x‖ ≤ ‖Mx‖)
    (hP : ‖Px‖ ≤ eta*‖x‖) : w^2*(m-eta)*‖x‖/h ≤ ‖I‖ := by
  rw [div_le_iff₀ hh0]
  have h1 : ‖HT I‖ ≤ h*‖I‖ := (HT.le_opNorm I).trans (mul_le_mul_of_nonneg_right hh (norm_nonneg _))
  rw [e, norm_smul, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg w)] at h1
  have h2 : ‖Mx‖ - ‖Px‖ ≤ ‖Px - Mx‖ := by rw [norm_sub_rev]; exact norm_sub_norm_le _ _
  have h3 : w^2*((m-eta)*‖x‖) ≤ w^2*‖Px - Mx‖ :=
    mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg w)
  linarith

/-- Equations (7.2935) and (7.2949): the exchanged energy is balanced at every pulse area. -/
theorem t7_exchange (d t : ℝ) : d*(Real.sin t)^2 + d*(Real.cos t)^2 = d := by
  rw [← mul_add, Real.sin_sq_add_cos_sq, mul_one]

/-- Theorem on the cylinder of height sqrt 3 R: equal second moments, isotropic inertia. -/
theorem cylinder_ball (R h : ℝ) (hh : h^2 = 3*R^2) :
    h^2/12 = R^2/4 ∧ R^2/4 + h^2/12 = R^2/2 := by constructor <;> linarith

/-- Theorem 35.26 (iii): the reverse field stays below the coercivity. -/
theorem t35_26_margin : (0.120:ℝ) + 0.768 < 1.200 := by norm_num

/-- Theorem 35.125 (iv), Step 7: rate and strength of the shifted outer field. -/
theorem t35_125_shift (B d x : ℝ) :
    (B*Real.sin x)^2 + (B*Real.cos x + d)^2 - B*(B + d*Real.cos x) = d*(d + B*Real.cos x) := by
  linear_combination B^2 * Real.sin_sq_add_cos_sq x

/-- Theorem 35.125 (iii), Step 4: strength of the outer field with a wrong coupling. -/
theorem t35_125_strength (B e x : ℝ) (he : -1 < e) (he' : e ≤ 1/2) :
    min 1 ((1+e)^2) ≤ (Real.cos x)^2 + (1+e)^2*(Real.sin x)^2 ∧
    (Real.cos x)^2 + (1+e)^2*(Real.sin x)^2 ≤ max 1 ((1+e)^2) := by
  have h := Real.sin_sq_add_cos_sq x
  have a := sq_nonneg (Real.sin x)
  have b := sq_nonneg (Real.cos x)
  constructor
  · have h1 := min_le_left 1 ((1+e)^2)
    have h2 := min_le_right 1 ((1+e)^2)
    nlinarith [mul_le_mul_of_nonneg_right h1 b, mul_le_mul_of_nonneg_right h2 a]
  · have h1 := le_max_left 1 ((1+e)^2)
    have h2 := le_max_right 1 ((1+e)^2)
    nlinarith [mul_le_mul_of_nonneg_right h1 b, mul_le_mul_of_nonneg_right h2 a]

/-- Theorem 35.127 and Theorem 35.68: the two silent conditions fix the currents up to one factor. -/
theorem t35_68_unique (u1 u2 u3 b1 b2 b3 : ℝ) (h : b3 ≠ b2) (h0 : u1+u2+u3 = 0)
    (h1 : b1*u1+b2*u2+b3*u3 = 0) :
    u2 = -(b3-b1)/(b3-b2)*u1 ∧ u3 = (b2-b1)/(b3-b2)*u1 := by
  have hd : b3 - b2 ≠ 0 := sub_ne_zero.mpr h
  constructor
  · rw [div_mul_eq_mul_div, eq_div_iff hd]; linear_combination b3*h0 - h1
  · rw [div_mul_eq_mul_div, eq_div_iff hd]; linear_combination h1 - b2*h0

/-- Theorem 35.68 (i): two silent windings on different spheres carry no current. -/
theorem t35_68_two (u1 u2 b1 b2 : ℝ) (h : b1 ≠ b2) (h0 : u1+u2 = 0) (h1 : b1*u1+b2*u2 = 0) :
    u1 = 0 ∧ u2 = 0 := by
  have h2 : (b1-b2)*u1 = 0 := by linear_combination h1 - b2*h0
  have h3 : u1 = 0 := (mul_eq_zero.mp h2).resolve_left (sub_ne_zero.mpr h)
  exact ⟨h3, by linarith⟩

/-- Theorem 35.69 (ii): a flux quantum is removed by a single-valued phase. -/
theorem t35_69 (n : ℤ) (x : ℂ) : Complex.exp (x + n*(2*Real.pi*Complex.I)) = Complex.exp x :=
  Complex.exp_periodic.int_mul n x

/-- Theorem 35.117 and Theorem 35.70: at equal coupling the pulse time is the same for all masses. -/
theorem t35_120_time (hb X P T1 T2 : ℝ) (hX : 0 < X) (hP : 0 < P) (h1 : X*P*T1 = Real.pi*hb)
    (h2 : X*P*T2 = Real.pi*hb) : T1 = T2 := by
  have : X*P ≠ 0 := by positivity
  exact mul_left_cancel₀ this (h1.trans h2.symm)

end MassBook
