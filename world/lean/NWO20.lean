import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.43(i), the direction of harm: if `b` is not a nonpositive multiple of `a ≠ 0`, some change of use has a
negative product with both. -/
theorem common_descent {κ : Type*} [Fintype κ] (a b : κ → ℝ) (ha : a ≠ 0)
    (hn : ¬ ∃ μ : ℝ, 0 ≤ μ ∧ ∀ k, b k = -μ * a k) :
    ∃ d : κ → ℝ, ∑ k, a k * d k < 0 ∧ ∑ k, b k * d k < 0 := by
  have key : ∀ s t : ℝ, ∑ k, a k * (-(s * a k + t * b k)) = -(s * ∑ k, a k * a k + t * ∑ k, a k * b k) ∧
      ∑ k, b k * (-(s * a k + t * b k)) = -(s * ∑ k, a k * b k + t * ∑ k, b k * b k) := by
    intro s t
    constructor
    · rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_neg_distrib]; exact sum_congr rfl (fun k _ => by ring)
    · rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_neg_distrib]; exact sum_congr rfl (fun k _ => by ring)
  obtain ⟨i, hi⟩ : ∃ i, a i ≠ 0 := by
    by_contra h; push_neg at h; exact ha (funext h)
  obtain ⟨j, hj⟩ : ∃ j, b j ≠ 0 := by
    by_contra h; push_neg at h; exact hn ⟨0, le_rfl, fun k => by simp [h k]⟩
  have hA : 0 < ∑ k, a k * a k :=
    sum_pos' (fun k _ => mul_self_nonneg _) ⟨i, mem_univ _, mul_self_pos.mpr hi⟩
  have hB : 0 < ∑ k, b k * b k :=
    sum_pos' (fun k _ => mul_self_nonneg _) ⟨j, mem_univ _, mul_self_pos.mpr hj⟩
  have sq : ∑ k, ((∑ k, a k * a k) * b k - (∑ k, a k * b k) * a k) ^ 2
      = (∑ k, a k * a k) * ((∑ k, a k * a k) * (∑ k, b k * b k) - (∑ k, a k * b k) ^ 2) := by
    set A := ∑ k, a k * a k with hAd
    set C := ∑ k, a k * b k with hCd
    have : ∑ k, (A * b k - C * a k) ^ 2
        = A ^ 2 * ∑ k, b k * b k - 2 * A * C * ∑ k, a k * b k + C ^ 2 * ∑ k, a k * a k := by
      have t : ∀ k, (A * b k - C * a k) ^ 2 = A ^ 2 * (b k * b k) - 2 * A * C * (a k * b k) + C ^ 2 * (a k * a k) :=
        fun k => by ring
      simp_rw [t]
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum]
    rw [this, ← hAd, ← hCd]; ring
  by_cases hC : 0 ≤ ∑ k, a k * b k
  · refine ⟨fun k => -(1 * a k + 1 * b k), ?_, ?_⟩
    · rw [(key 1 1).1]; linarith
    · rw [(key 1 1).2]; linarith
  · have hC' : ∑ k, a k * b k < 0 := not_le.mp hC
    have hD : 0 < (∑ k, a k * a k) * (∑ k, b k * b k) - (∑ k, a k * b k) ^ 2 := by
      by_contra hle
      have hle' := not_lt.mp hle
      have h0 : ∑ k, ((∑ k, a k * a k) * b k - (∑ k, a k * b k) * a k) ^ 2 = 0 := by
        refine le_antisymm ?_ (sum_nonneg (fun k _ => sq_nonneg _))
        rw [sq]; exact mul_nonpos_of_nonneg_of_nonpos hA.le hle'
      have h1 := (sum_eq_zero_iff_of_nonneg (fun k _ => sq_nonneg _)).mp h0
      refine hn ⟨-(∑ k, a k * b k) / (∑ k, a k * a k), div_nonneg (by linarith) hA.le, fun k => ?_⟩
      have h2 := pow_eq_zero_iff (two_ne_zero) |>.mp (h1 k (mem_univ k))
      field_simp
      linarith
    set A := ∑ k, a k * a k
    set B := ∑ k, b k * b k
    set C := ∑ k, a k * b k
    refine ⟨fun k => -((A * B + C ^ 2) * a k + (-(2 * A * C)) * b k), ?_, ?_⟩
    · rw [(key _ _).1]
      have : 0 < A * (A * B - C ^ 2) := mul_pos hA hD
      nlinarith
    · rw [(key _ _).2]
      have : 0 < (-C) * (A * B - C ^ 2) := mul_pos (by linarith) hD
      nlinarith

/-- Theorem 79.43(i): a list `h ≠ q` that does not lie on the way from `q` to the cost `c` harms somebody: there are two
uses and worths such that the first is best at `q`, the second at `h`, and worth less cost falls. -/
theorem only_safe {κ : Type*} [Fintype κ] (q h c : κ → ℝ) (hne : h ≠ q)
    (hn : ¬ ∃ l : ℝ, 0 < l ∧ l ≤ 1 ∧ ∀ k, h k = q k + l * (c k - q k)) :
    ∃ (x y : κ → ℝ) (Vx Vy : ℝ),
      Vy - ∑ k, q k * y k ≤ Vx - ∑ k, q k * x k ∧ Vx - ∑ k, h k * x k ≤ Vy - ∑ k, h k * y k ∧
      (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k) < 0 := by
  obtain ⟨d, h1, h2⟩ := common_descent (fun k => h k - q k) (fun k => h k - c k)
    (fun e => hne (funext fun k => by have := congrFun e k; simp at this; linarith))
    (by
      rintro ⟨μ, hμ, e⟩
      refine hn ⟨1 / (1 + μ), by positivity, by rw [div_le_one (by positivity)]; linarith, fun k => ?_⟩
      have := e k
      have hp : (1 + μ) ≠ 0 := by positivity
      field_simp
      simp only at this
      linarith)
  refine ⟨fun _ => 0, d, 0, ∑ k, h k * d k, ?_, ?_, ?_⟩
  · have : ∑ k, (h k - q k) * d k = ∑ k, h k * d k - ∑ k, q k * d k := by
      rw [← sum_sub_distrib]; exact sum_congr rfl (fun k _ => by ring)
    simp only [mul_zero, sum_const_zero]; linarith
  · simp
  · have : ∑ k, (h k - c k) * d k = ∑ k, h k * d k - ∑ k, c k * d k := by
      rw [← sum_sub_distrib]; exact sum_congr rfl (fun k _ => by ring)
    simp only [mul_zero, sum_const_zero]; linarith

/-- Theorem 79.43(iii): from one price `q` to the list `p + l c` with the same total. Whatever a cost `F` of the total may
be, worth less cost of all together does not fall. -/
theorem total_kept {ι κ : Type*} [Fintype ι] [Fintype κ] (c : κ → ℝ) (x y : ι → κ → ℝ) (Vx Vy : ι → ℝ)
    (q p l : ℝ) (F : ℝ → ℝ) (h0 : 0 < l) (h1 : l ≤ 1)
    (hq : ∀ i, Vy i - ∑ k, q * y i k ≤ Vx i - ∑ k, q * x i k)
    (hh : ∀ i, Vx i - ∑ k, (p + l * c k) * x i k ≤ Vy i - ∑ k, (p + l * c k) * y i k)
    (ht : ∑ i, ∑ k, y i k = ∑ i, ∑ k, x i k) :
    ∑ i, Vx i - ∑ i, ∑ k, c k * x i k - F (∑ i, ∑ k, x i k)
      ≤ ∑ i, Vy i - ∑ i, ∑ k, c k * y i k - F (∑ i, ∑ k, y i k) := by
  have a := sum_le_sum (fun i (_ : i ∈ univ) => hq i)
  have b := sum_le_sum (fun i (_ : i ∈ univ) => hh i)
  have e : ∀ z : ι → κ → ℝ, ∑ i, ∑ k, (p + l * c k) * z i k = p * ∑ i, ∑ k, z i k + l * ∑ i, ∑ k, c k * z i k := by
    intro z
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    refine sum_congr rfl (fun i _ => ?_)
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl (fun k _ => by ring)
  have e' : ∀ z : ι → κ → ℝ, ∑ i, ∑ k, q * z i k = q * ∑ i, ∑ k, z i k := by
    intro z; rw [mul_sum]; exact sum_congr rfl (fun i _ => (mul_sum _ _ _).symm)
  rw [sum_sub_distrib, sum_sub_distrib, e', e', ht] at a
  rw [sum_sub_distrib, sum_sub_distrib, e, e, ht] at b
  rw [ht]
  set Cx := ∑ i, ∑ k, c k * x i k
  set Cy := ∑ i, ∑ k, c k * y i k
  have g : l * Cy ≤ l * Cx := by linarith
  have g' : Cy ≤ Cx := le_of_mul_le_mul_left g h0
  nlinarith

/-- Theorem 79.43(ii): the gain is linear in the cost, so a cost that is right on average is enough. -/
theorem mean_cost {Ω κ : Type*} [Fintype Ω] [Fintype κ] (π : Ω → ℝ) (hπ : ∑ o, π o = 1) (c : Ω → κ → ℝ)
    (x y : κ → ℝ) (V : ℝ) :
    ∑ o, π o * (V - ∑ k, c o k * (y k - x k)) = V - ∑ k, (∑ o, π o * c o k) * (y k - x k) := by
  have : ∑ k, (∑ o, π o * c o k) * (y k - x k) = ∑ o, π o * ∑ k, c o k * (y k - x k) := by
    simp_rw [sum_mul, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl (fun o _ => sum_congr rfl (fun k _ => by ring))
  rw [this]
  simp_rw [mul_sub]
  rw [sum_sub_distrib, ← sum_mul, hπ, one_mul]

/-- Theorem 79.41(iii): a convex cost with the slope `c` at the new totals. -/
theorem convex_cost {ι κ : Type*} [Fintype ι] [Fintype κ] (C : (κ → ℝ) → ℝ) (c : κ → ℝ) (x y : ι → κ → ℝ)
    (Vx Vy : ι → ℝ) (hC : ∀ X, C (fun k => ∑ i, y i k) + ∑ k, c k * (X k - ∑ i, y i k) ≤ C X)
    (hG : ∀ i, 0 ≤ (Vy i - ∑ k, c k * y i k) - (Vx i - ∑ k, c k * x i k)) :
    ∑ i, Vx i - C (fun k => ∑ i, x i k) ≤ ∑ i, Vy i - C (fun k => ∑ i, y i k) := by
  have a := hC (fun k => ∑ i, x i k)
  have b := sum_nonneg (fun i (_ : i ∈ univ) => hG i)
  have e : ∀ z : ι → κ → ℝ, ∑ i, ∑ k, c k * z i k = ∑ k, c k * ∑ i, z i k := by
    intro z; rw [sum_comm]; exact sum_congr rfl (fun k _ => (mul_sum _ _ _).symm)
  have f : ∑ k, c k * (∑ i, x i k - ∑ i, y i k) = ∑ k, c k * ∑ i, x i k - ∑ k, c k * ∑ i, y i k := by
    rw [← sum_sub_distrib]; exact sum_congr rfl (fun k _ => by ring)
  simp only [sum_sub_distrib] at b
  rw [e, e] at b
  simp only at a
  rw [f] at a
  linarith

end NWO
