import Mathlib

namespace MassBook
open Matrix

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- Theorem 35.67 (i): a pulse that commutes with the energy leaves its mean unchanged. -/
theorem t35_67_energy (U H ρ : Matrix n n ℂ) (hU : Uᴴ * U = 1) (hc : U * H = H * U) :
    (H * (U * ρ * Uᴴ)).trace = (H * ρ).trace := by
  calc (H * (U * ρ * Uᴴ)).trace = ((H * U) * ρ * Uᴴ).trace := by simp only [Matrix.mul_assoc]
    _ = ((U * H) * ρ * Uᴴ).trace := by rw [hc]
    _ = (U * (H * ρ) * Uᴴ).trace := by simp only [Matrix.mul_assoc]
    _ = (Uᴴ * (U * (H * ρ))).trace := Matrix.trace_mul_comm _ _
    _ = ((Uᴴ * U) * (H * ρ)).trace := by simp only [Matrix.mul_assoc]
    _ = (H * ρ).trace := by rw [hU, Matrix.one_mul]

/-- Total probability is kept by every pulse. -/
theorem t_trace (U ρ : Matrix n n ℂ) (hU : Uᴴ * U = 1) : (U * ρ * Uᴴ).trace = ρ.trace := by
  rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, hU, Matrix.one_mul]

/-- Theorems 7.284 and 7.295: a unitary keeps the purity. -/
theorem t7_purity (U ρ : Matrix n n ℂ) (hU : Uᴴ * U = 1) :
    ((U * ρ * Uᴴ) * (U * ρ * Uᴴ)).trace = (ρ * ρ).trace := by
  have h : (U * ρ * Uᴴ) * (U * ρ * Uᴴ) = U * (ρ * ρ) * Uᴴ := by
    calc (U * ρ * Uᴴ) * (U * ρ * Uᴴ) = U * ρ * (Uᴴ * U) * ρ * Uᴴ := by simp only [Matrix.mul_assoc]
      _ = U * (ρ * ρ) * Uᴴ := by rw [hU, Matrix.mul_one]; simp only [Matrix.mul_assoc]
  rw [h, t_trace U _ hU]

/-- Theorem 7.295: a product of unitary blocks is unitary. -/
theorem t7_295 (A B : Matrix n n ℂ) (hA : Aᴴ * A = 1) (hB : Bᴴ * B = 1) :
    (A * B)ᴴ * (A * B) = 1 := by
  rw [Matrix.conjTranspose_mul]
  calc Bᴴ * Aᴴ * (A * B) = Bᴴ * (Aᴴ * A) * B := by simp only [Matrix.mul_assoc]
    _ = 1 := by rw [hA, Matrix.mul_one, hB]

/-- Theorem 7.277 and Lemma 7.286: matching partial isometries compose. -/
theorem t7_277 (J K P Q : Matrix n n ℂ) (h1 : Jᴴ * J = P) (h2 : Kᴴ * K = Q) (h3 : Q * J = J) :
    (K * J)ᴴ * (K * J) = P := by
  rw [Matrix.conjTranspose_mul]
  calc Jᴴ * Kᴴ * (K * J) = Jᴴ * ((Kᴴ * K) * J) := by simp only [Matrix.mul_assoc]
    _ = P := by rw [h2, h3, h1]

/-- Lemma 7.270: a block that lowers the store by delta. -/
theorem t7_270 (H P P' X : Matrix n n ℂ) (E d : ℂ) (h1 : H * P = E • P)
    (h2 : P' * H = (E + d) • P') :
    H * (P * X * P') - (P * X * P') * H = (-d) • (P * X * P') := by
  have a : H * (P * X * P') = E • (P * X * P') := by
    calc H * (P * X * P') = (H * P) * X * P' := by simp only [Matrix.mul_assoc]
      _ = E • (P * X * P') := by rw [h1]; simp only [Matrix.smul_mul]
  have b : (P * X * P') * H = (E + d) • (P * X * P') := by
    rw [Matrix.mul_assoc, h2, Matrix.mul_smul]
  rw [a, b, ← sub_smul]; congr 1; ring

/-- Equation (7.2948): matched ports conserve the sum of the two energies. -/
theorem t7_port (HD HT V : Matrix n n ℂ) (d : ℂ) (h1 : HD * V - V * HD = (-d) • V)
    (h2 : HT * V - V * HT = d • V) : (HD + HT) * V - V * (HD + HT) = 0 := by
  have : (HD + HT) * V - V * (HD + HT) = (HD * V - V * HD) + (HT * V - V * HT) := by
    rw [Matrix.add_mul, Matrix.mul_add]; abel
  rw [this, h1, h2, ← add_smul, neg_add_cancel, zero_smul]

/-- Proposition 4.1: the plane pulse is null. -/
theorem t4_1_null (c b : ℝ) : (c*b)^2 - c^2*b^2 = 0 := by ring

/-- Proposition 4.1: flux derivative of a disk in a field with gradient beta. -/
theorem t4_1_flux (A b0 β x : ℝ) : HasDerivAt (fun x => A*(b0 + β*x)) (A*β) x := by
  simpa using (((hasDerivAt_id x).const_mul β).const_add b0).const_mul A

/-- Corollary 35.62: internal forces that come in opposite pairs have no resultant. -/
theorem t35_62 {ι : Type*} [Fintype ι] (F : ι → ι → ℝ) (h : ∀ i j, F i j = -F j i) :
    ∑ i, ∑ j, F i j = 0 := by
  have h1 : ∑ i, ∑ j, F i j = -∑ i, ∑ j, F i j := by
    calc ∑ i, ∑ j, F i j = ∑ j, ∑ i, F i j := Finset.sum_comm
      _ = ∑ j, ∑ i, -F j i := by simp only [← h]
      _ = -∑ i, ∑ j, F i j := by simp only [Finset.sum_neg_distrib]
  linarith

/-- Theorem 35.123, Step 3: critical points of the reduced gate. -/
theorem t35_123_roots (r x : ℝ) (h : r ≤ 1) (hx : x = 1 + Real.sqrt (1-r) ∨ x = 1 - Real.sqrt (1-r)) :
    x^2 - 2*x + r = 0 := by
  have hs := Real.sq_sqrt (show 0 ≤ 1 - r by linarith)
  rcases hx with rfl | rfl <;> nlinarith

/-- Theorem 35.123, Step 4: value of the reduced gate at the outer point. -/
theorem t35_123_value (r x : ℝ) (h : r = 2*x - x^2) :
    r*x/2 - x^2/2 + x^3/6 = x^2*(3-2*x)/6 := by rw [h]; ring

/-- Theorem on the patterned layer: the two numerical factors. -/
theorem layer_factors : (3/2:ℝ)^2 * 2 * (4/3) = 6 ∧ (5/3:ℝ)^2 * 6 * (1/4) * (8/15) = 20/9 := by
  constructor <;> norm_num

/-- Three-body machine: net step of the store in one cycle. -/
theorem machine_step (ph pc : ℝ) : ph*(1-pc) - pc*(1-ph) = ph - pc := by ring

/-- Three-body machine: the sign of the step follows from the two ratios. -/
theorem machine_sign (x y : ℝ) (h : x < y) : 1/(1+Real.exp y) < 1/(1+Real.exp x) := by
  apply one_div_lt_one_div_of_lt
  · positivity
  · have := Real.exp_lt_exp.mpr h; linarith

/-- Converter: the stated amplitudes solve the steady state. -/
theorem converter_state (k1 k2 G s : ℝ) (h1 : 0 < k1) (h2 : 0 < k2) :
    let C := 4*G^2/(k1*k2)
    let a := 2*s/(k1*(1+C))
    let b := 2*G*a/k2
    k1*a/2 + G*b = s := by
  intro C a b
  have hC : 0 ≤ C := by positivity
  have h : 1 + C ≠ 0 := by positivity
  have h3 : k1*(1+C) = k1 + 4*G^2/k2 := by simp only [C]; field_simp; ring
  have h4 : k1 + 4*G^2/k2 ≠ 0 := by positivity
  simp only [b, a, h3]
  field_simp
  ring

/-- Clock: the probability read at a fringe lies between zero and one. -/
theorem clock_prob (x : ℝ) : 0 ≤ (1 + Real.cos x)/2 ∧ (1 + Real.cos x)/2 ≤ 1 := by
  constructor <;> linarith [Real.neg_one_le_cos x, Real.cos_le_one x]

/-- Common-mode gate: the phase integral over one period. -/
theorem ghz_integral (v : ℝ) (hv : v ≠ 0) :
    ∫ t in (0:ℝ)..(2*Real.pi/v), (1 - Real.cos (v*t)) = 2*Real.pi/v := by
  have h : ∀ t : ℝ, HasDerivAt (fun t => t - Real.sin (v*t)/v) (1 - Real.cos (v*t)) t := by
    intro t
    have h0 : HasDerivAt (fun t : ℝ => v*t) v t := by simpa using (hasDerivAt_id t).const_mul v
    have h1 := (hasDerivAt_id t).sub (h0.sin.div_const v)
    convert h1 using 1
    field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => h t)
    ((continuous_const.sub (Real.continuous_cos.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)]
  rw [show v*(2*Real.pi/v) = 2*Real.pi by field_simp]
  simp

/-- Theorem 35.95: weight balanced by the constant force density, for every volume. -/
theorem t35_95 (M S ρ g V : ℝ) (h : M*S = ρ*g) : M*S*V - ρ*V*g = 0 := by rw [h]; ring

/-- Theorem 35.121: the time bound for electrons on a ring. -/
theorem t35_121_ring (N e m ϱ h ν Δ : ℝ) (hN : 0 < N) (he : 0 < e) (hm : 0 < m) (hr : 0 < ϱ)
    (hh : 0 < h) (hν : 0 < ν) (hΔ : 0 < Δ) :
    (Real.pi*h/(2*Real.pi*h*ν/e))^2 * (2/(Δ*(N*e^2/(4*Real.pi^2*ϱ^2*m))))
      = (Real.pi*ϱ/ν)^2 * (2*m/(N*Δ)) := by
  have := Real.pi_pos
  field_simp
  ring

/-- Theorem 35.103 (i): an operator of the atoms commutes with a pulse on the branch. -/
theorem t35_103_atoms (A : Matrix n n ℂ) (X : Matrix (Fin 2) (Fin 2) ℂ) (ρ : Matrix n n ℂ)
    (σ : Matrix (Fin 2) (Fin 2) ℂ) (h : (X * σ * Xᴴ).trace = σ.trace) :
    (A * ρ).trace * (X * σ * Xᴴ).trace = (A * ρ).trace * σ.trace := by rw [h]

end MassBook
