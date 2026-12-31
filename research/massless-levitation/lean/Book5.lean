import Mathlib

namespace MassBook
open Matrix

/-- Theorem 35.19, first static condition for one pair: the quadratic form is positive. -/
theorem t35_19_form (L1 L2 b x y : ℝ) (h1 : 0 < L1) (h : b^2/L1 < L2) (hxy : x ≠ 0 ∨ y ≠ 0) :
    0 < L1*x^2 + 2*b*x*y + L2*y^2 := by
  have e : L1*x^2 + 2*b*x*y + L2*y^2 = L1*(x + b*y/L1)^2 + (L2 - b^2/L1)*y^2 := by
    field_simp; ring
  rw [e]
  have h2 : 0 < L2 - b^2/L1 := sub_pos.mpr h
  by_cases hy : y = 0
  · subst hy
    have hx : x ≠ 0 := by simpa using hxy
    simp; positivity
  · have : 0 < y^2 := by positivity
    have h3 : 0 ≤ L1*(x + b*y/L1)^2 := by positivity
    have h4 : 0 < (L2 - b^2/L1)*y^2 := mul_pos h2 this
    linarith

/-- Theorem 25.47: success probabilities of the phase-averaged receiver. -/
theorem t25_47 (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    0 ≤ (1 - Real.exp (-x))*(1 - Real.exp (-y)) ∧
    (1 - Real.exp (-x))*(1 - Real.exp (-y)) ≤ 1 := by
  have a1 : Real.exp (-x) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have b1 : Real.exp (-y) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have a0 := Real.exp_pos (-x)
  have b0 := Real.exp_pos (-y)
  constructor
  · exact mul_nonneg (by linarith) (by linarith)
  · nlinarith

/-- Corollary 17.22: deficit of the four-momentum for nearly parallel flow. -/
theorem t17_22 (E P k : ℝ) (hE : 0 < E) (hk : 0 ≤ k) (h : k*E ≤ P) :
    (E^2 - P^2)/E ≤ (1 - k^2)*E := by
  rw [div_le_iff₀ hE]
  have : (k*E)^2 ≤ P^2 := pow_le_pow_left₀ (by positivity) h 2
  nlinarith

/-- Corollary 35.122: the stress that a distance requires. -/
theorem t35_122 (a P S D : ℝ) (ha : 0 ≤ a) (h1 : a*D ≤ P) (h2 : a*P ≤ S) : a^2*D ≤ S := by
  nlinarith [mul_le_mul_of_nonneg_left h1 ha]

/-- Theorem 35.129 (iii): losses of a chain of ports add at most. -/
theorem port_chain {ι : Type*} [DecidableEq ι] (s : Finset ι) (l : ι → ℝ)
    (h0 : ∀ i ∈ s, 0 ≤ l i) (h1 : ∀ i ∈ s, l i ≤ 1) :
    1 - ∑ i ∈ s, l i ≤ ∏ i ∈ s, (1 - l i) ∧ ∏ i ∈ s, (1 - l i) ≤ 1 := by
  induction s using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    have ih' := ih (fun i hi => h0 i (Finset.mem_insert_of_mem hi))
      (fun i hi => h1 i (Finset.mem_insert_of_mem hi))
    rw [Finset.sum_insert ha, Finset.prod_insert ha]
    have a0 := h0 a (Finset.mem_insert_self a s)
    have a1 := h1 a (Finset.mem_insert_self a s)
    have p0 : 0 ≤ ∏ i ∈ s, (1 - l i) := Finset.prod_nonneg fun i hi =>
      sub_nonneg.mpr (h1 i (Finset.mem_insert_of_mem hi))
    constructor <;> nlinarith [ih'.1, ih'.2]

/-- Theorem 35.132 (i): the full flux matrix is singular when the rotation block is. -/
theorem harness_full (S B M : Matrix (Fin 3) (Fin 3) ℝ) (h : M.det = 0) :
    (Matrix.fromBlocks S B 0 M).det = 0 := by
  rw [Matrix.det_fromBlocks_zero₂₁, h, mul_zero]

/-- Theorem 35.132 (ii): it is regular when both blocks are. -/
theorem harness_regular (S B M : Matrix (Fin 3) (Fin 3) ℝ) (h1 : S.det ≠ 0) (h2 : M.det ≠ 0) :
    (Matrix.fromBlocks S B 0 M).det ≠ 0 := by
  rw [Matrix.det_fromBlocks_zero₂₁]; exact mul_ne_zero h1 h2

/-- Theorem 35.67 (iv): a record A in one factor is not changed by a pulse on the other factor. -/
theorem no_signal {n m : Type*} [Fintype n] [Fintype m] [DecidableEq n] [DecidableEq m]
    (A : Matrix n n ℂ) (U : Matrix m m ℂ) (hU : Uᴴ * U = 1) (ρ : Matrix (n × m) (n × m) ℂ) :
    (kroneckerMap (· * ·) A (1 : Matrix m m ℂ) *
      (kroneckerMap (· * ·) (1 : Matrix n n ℂ) U * ρ * (kroneckerMap (· * ·) (1 : Matrix n n ℂ) U)ᴴ)).trace
      = (kroneckerMap (· * ·) A (1 : Matrix m m ℂ) * ρ).trace := by
  set V := kroneckerMap (· * ·) (1 : Matrix n n ℂ) U with hV
  set B := kroneckerMap (· * ·) A (1 : Matrix m m ℂ) with hB
  have c : B * V = V * B := by
    have a := Matrix.mul_kronecker_mul A (1 : Matrix n n ℂ) (1 : Matrix m m ℂ) U
    have b := Matrix.mul_kronecker_mul (1 : Matrix n n ℂ) A U (1 : Matrix m m ℂ)
    simp only [Matrix.mul_one, Matrix.one_mul] at a b
    exact a.symm.trans b
  have u : Vᴴ * V = 1 := by
    have a := Matrix.mul_kronecker_mul (1 : Matrix n n ℂ) (1 : Matrix n n ℂ) Uᴴ U
    have t : Vᴴ = kroneckerMap (· * ·) (1 : Matrix n n ℂ) Uᴴ := by
      rw [hV]; ext ⟨i, j⟩ ⟨k, l⟩
      simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, Matrix.one_apply, eq_comm]
      split_ifs <;> simp
    rw [t, hV]
    simp only [Matrix.mul_one, hU] at a
    rw [← a]; exact Matrix.one_kronecker_one
  calc (B * (V * ρ * Vᴴ)).trace = ((B * V) * ρ * Vᴴ).trace := by simp only [Matrix.mul_assoc]
    _ = (V * (B * ρ) * Vᴴ).trace := by rw [c]; simp only [Matrix.mul_assoc]
    _ = (Vᴴ * (V * (B * ρ))).trace := Matrix.trace_mul_comm _ _
    _ = ((Vᴴ * V) * (B * ρ)).trace := by simp only [Matrix.mul_assoc]
    _ = (B * ρ).trace := by rw [u, Matrix.one_mul]

/-- Section 36.4: a measured value against the conclusion refutes the hypothesis, not the theorem. -/
theorem objection (H C : Prop) (thm : H → C) (measured : ¬C) : ¬H ∧ (H → C) :=
  ⟨fun h => measured (thm h), thm⟩

/-- Theorem 35.119, orthogonal case: the exchange of two orthogonal unit vectors is an involution
on their span. -/
theorem t35_119_swap {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] (a b : H)
    (ha : inner (𝕜 := ℂ) a a = 1) (hb : inner (𝕜 := ℂ) b b = 1) (hab : inner (𝕜 := ℂ) a b = 0)
    (hba : inner (𝕜 := ℂ) b a = 0) :
    (inner (𝕜 := ℂ) a a) • b + (inner (𝕜 := ℂ) b a) • a = b ∧
    (inner (𝕜 := ℂ) a b) • b + (inner (𝕜 := ℂ) b b) • a = a := by
  rw [ha, hb, hab, hba]; simp

end MassBook
