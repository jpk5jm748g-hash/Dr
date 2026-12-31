import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.41(i): the gain in worth less cost lies between two numbers that prices, costs and meters give.
Only that each choice is best at its price is used. -/
theorem certificate {κ : Type*} [Fintype κ] (q h c x y : κ → ℝ) (Vx Vy : ℝ)
    (hq : Vy - ∑ k, q k * y k ≤ Vx - ∑ k, q k * x k)
    (hh : Vx - ∑ k, h k * x k ≤ Vy - ∑ k, h k * y k) :
    ∑ k, (h k - c k) * (y k - x k) ≤ (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k) ∧
    (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k) ≤ ∑ k, (q k - c k) * (y k - x k) := by
  have e : ∀ p : κ → ℝ, ∑ k, (p k - c k) * (y k - x k)
      = ∑ k, p k * y k - ∑ k, p k * x k - ∑ k, c k * y k + ∑ k, c k * x k := by
    intro p
    rw [← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl (fun k _ => by ring)
  rw [e h, e q]
  constructor <;> linarith

/-- Theorem 79.41(ii): a price list that goes the part `l` of the way to cost never does harm. -/
theorem part_of_the_way {κ : Type*} [Fintype κ] (q c x y : κ → ℝ) (Vx Vy l : ℝ) (h0 : 0 < l) (h1 : l ≤ 1)
    (hq : Vy - ∑ k, q k * y k ≤ Vx - ∑ k, q k * x k)
    (hh : Vx - ∑ k, (q k + l * (c k - q k)) * x k ≤ Vy - ∑ k, (q k + l * (c k - q k)) * y k) :
    0 ≤ (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k) := by
  obtain ⟨a, b⟩ := certificate q (fun k => q k + l * (c k - q k)) c x y Vx Vy hq hh
  have e1 : ∑ k, (q k + l * (c k - q k) - c k) * (y k - x k) = (1 - l) * ∑ k, (q k - c k) * (y k - x k) := by
    rw [mul_sum]; exact sum_congr rfl (fun k _ => by ring)
  have a' : (1 - l) * ∑ k, (q k - c k) * (y k - x k) ≤ (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k) := by
    rw [← e1]; exact a
  set S := ∑ k, (q k - c k) * (y k - x k)
  set G := (Vy - ∑ k, c k * y k) - (Vx - ∑ k, c k * x k)
  have hS : 0 ≤ S := by
    by_contra hn
    have hn' : S < 0 := not_le.mp hn
    nlinarith [mul_pos_of_neg_of_neg hn' (by linarith : -l < 0)]
  exact le_trans (mul_nonneg (by linarith) hS) a'

/-- Theorem 79.42(i): a list with a one at a busiest hour is a subgradient of the highest load. -/
theorem busiest_subgradient {κ : Type*} [Fintype κ] (L Z : κ → ℝ) (b : κ) (M : ℝ)
    (hb : ∀ k, L k ≤ L b) (hM : ∀ k, L k + Z k ≤ M) : L b + Z b ≤ M ∧ ∀ k, L k ≤ L b :=
  ⟨hM b, hb⟩

/-- Theorem 79.47(i): what is felt adds up to the rise of what one is used to, divided by the speed of getting used to it. -/
theorem felt_sum (x r : ℕ → ℝ) (α : ℝ) (ha : α ≠ 0) (h : ∀ t, r (t + 1) = (1 - α) * r t + α * x t) (T : ℕ) :
    ∑ t ∈ range T, (x t - r t) = (r T - r 0) / α := by
  induction T with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, h n]
    field_simp
    ring

/-- Theorem 79.48(iii): the prize that a kept counter needs is at most the one that a counter needs which starts again. -/
theorem kept_counter_cheaper (ρ s w : ℝ) (hs : 0 < s) (h : s ≤ ρ) (hw : 0 ≤ w) (N : ℕ) :
    w * ∑ j ∈ range N, (ρ⁻¹) ^ j ≤ w * ∑ j ∈ range N, (s⁻¹) ^ j := by
  have hρ : 0 < ρ := lt_of_lt_of_le hs h
  refine mul_le_mul_of_nonneg_left (sum_le_sum (fun j _ => ?_)) hw
  exact pow_le_pow_left₀ (inv_nonneg.mpr hρ.le) (inv_anti₀ hs h) j

/-- Theorem 79.49(ii): if each stage gives at least `ε` more and no more than `B` can be had, there are at most `B/ε` stages. -/
theorem stages_end (g : ℕ → ℝ) (ε B : ℝ) (he : 0 < ε) (h0 : 0 ≤ g 0) (T : ℕ)
    (hs : ∀ t < T, g t + ε ≤ g (t + 1)) (hB : g T ≤ B) : (T : ℝ) ≤ B / ε := by
  have k : ∀ n ≤ T, (n : ℝ) * ε ≤ g n := by
    intro n
    induction n with
    | zero => intro _; simpa using h0
    | succ m ih =>
      intro hm
      have a := ih (by omega)
      have b := hs m (by omega)
      push_cast
      linarith
  rw [le_div_iff₀ he]
  exact le_trans (k T le_rfl) hB

end NWO
