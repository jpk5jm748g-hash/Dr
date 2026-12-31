import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.48(i): the worth of going on for ever with a counter that is kept, `m` successes before the prize.
`w = e/(δ a)`, `ρ = δ a/(1 - δ (1 - a))`. -/
noncomputable def keepV (ρ w P : ℝ) : ℕ → ℝ
  | 0 => P
  | m + 1 => ρ * (keepV ρ w P m - w)

theorem keepV_recursion (a δ e P : ℝ) (ha : 0 < a) (ha1 : a ≤ 1) (hd : 0 < δ) (hd1 : δ < 1) (m : ℕ) :
    keepV (δ * a / (1 - δ * (1 - a))) (e / (δ * a)) P (m + 1)
      = -e + δ * (a * keepV (δ * a / (1 - δ * (1 - a))) (e / (δ * a)) P m
          + (1 - a) * keepV (δ * a / (1 - δ * (1 - a))) (e / (δ * a)) P (m + 1)) := by
  have h : 0 < 1 - δ * (1 - a) := by nlinarith
  have h' : 1 - δ * (1 - a) ≠ 0 := h.ne'
  have hda : δ * a ≠ 0 := (mul_pos hd ha).ne'
  simp only [keepV]
  set K := keepV (δ * a / (1 - δ * (1 - a))) (e / (δ * a)) P m
  have e1 : δ * a / (1 - δ * (1 - a)) * (K - e / (δ * a)) = (δ * a * K - e) / (1 - δ * (1 - a)) := by
    field_simp
    ring
  rw [e1]
  field_simp
  ring

theorem keepV_closed (ρ w P : ℝ) (hρ : ρ ≠ 0) (m : ℕ) :
    keepV ρ w P m = ρ ^ m * (P - w * ∑ j ∈ range m, (ρ⁻¹) ^ j) := by
  induction m with
  | zero => simp [keepV]
  | succ n ih =>
    rw [keepV, ih, sum_range_succ]
    have : ρ ^ n * (ρ⁻¹) ^ n = 1 := by rw [← mul_pow, mul_inv_cancel₀ hρ, one_pow]
    rw [pow_succ]
    linear_combination (-(ρ * w)) * (1 - this) + (ρ * w) * (1 - this) + (ρ * w) * (this - 1)

/-- Theorem 79.48(i): she begins exactly if the prize covers the bound, and then every later worth is positive as well. -/
theorem keep_iff (ρ w P : ℝ) (h0 : 0 < ρ) (m : ℕ) :
    0 ≤ keepV ρ w P m ↔ w * ∑ j ∈ range m, (ρ⁻¹) ^ j ≤ P := by
  rw [keepV_closed ρ w P h0.ne']
  constructor
  · intro h
    by_contra hn
    have := mul_neg_of_pos_of_neg (pow_pos h0 m) (by linarith [not_le.mp hn] : P - w * ∑ j ∈ range m, (ρ⁻¹) ^ j < 0)
    linarith
  · intro h; exact mul_nonneg (pow_pos h0 m).le (by linarith)

theorem keep_goes_on (ρ w P : ℝ) (h0 : 0 < ρ) (hw : 0 ≤ w) (m n : ℕ) (hmn : m ≤ n) (h : 0 ≤ keepV ρ w P n) :
    0 ≤ keepV ρ w P m := by
  rw [keep_iff ρ w P h0] at h ⊢
  refine le_trans (mul_le_mul_of_nonneg_left ?_ hw) h
  exact sum_le_sum_of_subset_of_nonneg (range_mono hmn) (fun j _ _ => pow_nonneg (inv_nonneg.mpr h0.le) j)

/-- Theorem 79.48(iii): if she never wants to stop, the payments add up to at least the even ones. `S n` is the worth after
`n` successes, `x n` the payment for success `n+1` less `w`. -/
theorem even_pay_is_least (S x : ℕ → ℝ) (ρ : ℝ) (h0 : 0 < ρ) (h1 : ρ ≤ 1) (N : ℕ) (hN : S N = 0)
    (hr : ∀ n < N, S n = ρ * (S (n + 1) + x n)) (hS : ∀ n ≤ N, 0 ≤ S n) : 0 ≤ ∑ n ∈ range N, x n := by
  have k : ∀ M ≤ N, S 0 - S M ≤ ∑ n ∈ range M, x n := by
    intro M
    induction M with
    | zero => intro _; simp
    | succ m ih =>
      intro hm
      have a := ih (by omega)
      have b := hr m (by omega)
      have c := hS m (by omega)
      rw [sum_range_succ]
      have d : S m ≤ S (m + 1) + x m := by
        by_contra hn
        have hn' := not_le.mp hn
        have : ρ * (S (m + 1) + x m) < S m := by
          by_cases hs : 0 ≤ S (m + 1) + x m
          · calc ρ * (S (m + 1) + x m) ≤ 1 * (S (m + 1) + x m) := mul_le_mul_of_nonneg_right h1 hs
              _ < S m := by linarith
          · have := mul_neg_of_pos_of_neg h0 (not_le.mp hs); linarith
        linarith
      linarith
  have := k N le_rfl
  rw [hN] at this
  linarith [hS 0 (Nat.zero_le N)]

/-- Theorem 79.35(ii): at one price with the old bill for the old use nobody loses, and the supplier has what he had. -/
theorem one_price {ι : Type*} [Fintype ι] (v : ι → ℝ → ℝ) (x y B : ι → ℝ) (p : ℝ) (C : ℝ → ℝ)
    (hb : ∀ i z, v i z - p * z ≤ v i (y i) - p * y i) (ht : ∑ i, y i = ∑ i, x i) :
    (∀ i, v i (x i) - B i ≤ v i (y i) - (B i + p * (y i - x i))) ∧
    ∑ i, (B i + p * (y i - x i)) - C (∑ i, y i) = ∑ i, B i - C (∑ i, x i) := by
  refine ⟨fun i => by have := hb i (x i); linarith, ?_⟩
  rw [ht, sum_add_distrib, ← mul_sum, sum_sub_distrib, ht, sub_self, mul_zero, add_zero]

/-- Theorem 79.35(iii): no division of the same total is worth more. -/
theorem best_division {ι : Type*} [Fintype ι] (v : ι → ℝ → ℝ) (y z : ι → ℝ) (p : ℝ)
    (hb : ∀ i w, v i w - p * w ≤ v i (y i) - p * y i) (ht : ∑ i, z i = ∑ i, y i) :
    ∑ i, v i (z i) ≤ ∑ i, v i (y i) := by
  have a := sum_le_sum (fun i (_ : i ∈ univ) => hb i (z i))
  rw [sum_sub_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ht] at a
  linarith

/-- Theorem 79.36: the meters bound the gain of a household along any list of prices. -/
theorem meters_bound (v : ℝ → ℝ) (P y : ℕ → ℝ) (x0 : ℝ) (hb : ∀ j z, v z - P j * z ≤ v (y j) - P j * y j) (N : ℕ) :
    ∑ j ∈ range N, (P j - P (j + 1)) * (y j - x0)
        ≤ (v (y N) - P N * (y N - x0)) - (v (y 0) - P 0 * (y 0 - x0)) ∧
    (v (y N) - P N * (y N - x0)) - (v (y 0) - P 0 * (y 0 - x0))
        ≤ ∑ j ∈ range N, (P j - P (j + 1)) * (y (j + 1) - x0) := by
  induction N with
  | zero => simp
  | succ n ih =>
    obtain ⟨a, b⟩ := ih
    rw [sum_range_succ, sum_range_succ]
    have c := hb (n + 1) (y n)
    have d := hb n (y (n + 1))
    constructor <;> nlinarith

/-- Theorem 68.62: a tax reform with payments from records. The treasury gains the new taxes on the change of sales. -/
theorem tax_reform {κ : Type*} [Fintype κ] (t0 t1 X0 X1 : κ → ℝ) :
    ∑ k, t1 k * X1 k - ∑ k, t0 k * X0 k - ∑ k, (t1 k - t0 k) * X0 k = ∑ k, t1 k * (X1 k - X0 k) := by
  rw [← sum_sub_distrib, ← sum_sub_distrib]; exact sum_congr rfl (fun k _ => by ring)

/-- Theorem 68.62(iii): if all taxes are cut in the same proportion the treasury does not lose. -/
theorem tax_cut {κ : Type*} [Fintype κ] (p t X0 X1 : κ → ℝ) (l : ℝ) (h0 : 0 ≤ l) (h1 : l < 1)
    (hb : ∑ k, (p k + l * t k) * (X1 k - X0 k) = 0) (hr : 0 ≤ ∑ k, (p k + t k) * (X1 k - X0 k)) :
    0 ≤ ∑ k, l * t k * (X1 k - X0 k) := by
  have e : ∑ k, (p k + t k) * (X1 k - X0 k) - ∑ k, (p k + l * t k) * (X1 k - X0 k)
      = (1 - l) * ∑ k, t k * (X1 k - X0 k) := by
    rw [← sum_sub_distrib, mul_sum]; exact sum_congr rfl (fun k _ => by ring)
  have e2 : ∑ k, l * t k * (X1 k - X0 k) = l * ∑ k, t k * (X1 k - X0 k) := by
    rw [mul_sum]; exact sum_congr rfl (fun k _ => by ring)
  rw [hb, sub_zero] at e
  rw [e] at hr
  rw [e2]
  exact mul_nonneg h0 (nonneg_of_mul_nonneg_right hr (by linarith))

end NWO
