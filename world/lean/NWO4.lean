/- Formal proofs, fourth part: Chapter 79. -/
import Mathlib
open Finset

namespace NWO

/-- Theorem 79.4(i): what an act costs society is at most what does not come back to its author. -/
theorem comes_back {n : ℕ} (a e : Fin n → ℝ) (γ : ℝ) (h : ∑ j, a j * e j ≤ γ) :
    ∑ j, e j - γ ≤ ∑ j, (1 - a j) * e j := by
  have : ∑ j, (1 - a j) * e j = ∑ j, e j - ∑ j, a j * e j := by
    rw [← Finset.sum_sub_distrib]; apply Finset.sum_congr rfl; intro j _; ring
  linarith

/-- Theorem 79.4(ii): no smaller bound holds. -/
theorem comes_back_sharp (a : ℝ) (h : a < 1) (d : ℝ) (hd : 0 < d) :
    ∃ e γ : ℝ, a * e < γ ∧ (1 - a) * e - d < e - γ ∧ 0 < (1 - a) * e :=
  ⟨1, a + d / 2, by linarith, by linarith, by linarith⟩

/-- Theorem 79.2(iv): what can be given to each of n sides beyond the worth of war. -/
theorem peace_floor {n : ℕ} (hn : 0 < n) (V : ℝ) (W : Fin n → ℝ) :
    IsGreatest {l : ℝ | ∃ x : Fin n → ℝ, ∑ i, x i = V ∧ ∀ i, W i + l ≤ x i} ((V - ∑ i, W i) / n) := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  constructor
  · refine ⟨fun i => W i + (V - ∑ i, W i) / n, ?_, fun i => le_refl _⟩
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp
  · rintro l ⟨x, hx, h⟩
    have h1 : ∑ i, (W i + l) ≤ ∑ i, x i := Finset.sum_le_sum fun i _ => h i
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hx] at h1
    rw [le_div_iff₀ hn']; linarith

/-- Theorem 79.1, the easy half and the price: any weights bound what can be reached. -/
theorem weights_bound {X : Type} {n : ℕ} (L : Fin n → X → ℝ) (w ε : Fin n → ℝ) (Λ l : ℝ)
    (hw : ∀ r, 0 ≤ w r) (h1 : ∑ r, w r = 1) (hΛ : ∀ x, ∑ r, w r * L r x ≤ Λ)
    (x : X) (hx : ∀ r, l ≤ L r x + ε r) : l ≤ Λ + ∑ r, w r * ε r := by
  have h2 : ∑ r, w r * l ≤ ∑ r, w r * (L r x + ε r) :=
    Finset.sum_le_sum fun r _ => mul_le_mul_of_nonneg_left (hx r) (hw r)
  rw [← Finset.sum_mul, h1, one_mul] at h2
  have h3 : ∑ r, w r * (L r x + ε r) = ∑ r, w r * L r x + ∑ r, w r * ε r := by
    rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro r _; ring
  linarith [hΛ x]

/-- A requirement with a positive weight is met exactly at a best choice. -/
theorem tight {n : ℕ} (w v : Fin n → ℝ) (Λ : ℝ) (hw : ∀ r, 0 ≤ w r) (h1 : ∑ r, w r = 1)
    (h : ∑ r, w r * v r ≤ Λ) (hv : ∀ r, Λ ≤ v r) (r : Fin n) (hr : 0 < w r) : v r = Λ := by
  by_contra hne
  have hlt : Λ < v r := lt_of_le_of_ne (hv r) (Ne.symm hne)
  have : ∑ s, w s * Λ < ∑ s, w s * v s :=
    Finset.sum_lt_sum (fun s _ => mul_le_mul_of_nonneg_left (hv s) (hw s))
      ⟨r, mem_univ r, mul_lt_mul_of_pos_left hlt hr⟩
  rw [← Finset.sum_mul, h1, one_mul] at this
  linarith
end NWO

#print axioms NWO.comes_back
#print axioms NWO.comes_back_sharp
#print axioms NWO.peace_floor
#print axioms NWO.weights_bound
#print axioms NWO.tight
