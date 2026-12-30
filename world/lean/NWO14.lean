import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.37(ii): with any tastes and any number of hours, no division of the same totals of
electricity and money is as good for all and better for one. -/
theorem no_better_division {ι κ : Type*} [Fintype ι] [Fintype κ]
    (u : ι → (κ → ℝ) → ℝ → ℝ) (p : κ → ℝ) (x : ι → κ → ℝ) (m : ι → ℝ)
    (y : ι → κ → ℝ) (n : ι → ℝ)
    (hw : ∀ i z r, u i (y i) (n i) ≤ u i z r → m i + ∑ k, p k * x i k ≤ r + ∑ k, p k * z k)
    (hs : ∀ i z r, u i (y i) (n i) < u i z r → m i + ∑ k, p k * x i k < r + ∑ k, p k * z k)
    (z : ι → κ → ℝ) (r : ι → ℝ)
    (hz : ∀ k, ∑ i, z i k = ∑ i, x i k) (hr : ∑ i, r i = ∑ i, m i)
    (h1 : ∀ i, u i (y i) (n i) ≤ u i (z i) (r i)) :
    ¬ ∃ j, u j (y j) (n j) < u j (z j) (r j) := by
  rintro ⟨j, hj⟩
  have h : ∑ i, (m i + ∑ k, p k * x i k) < ∑ i, (r i + ∑ k, p k * z i k) :=
    Finset.sum_lt_sum (fun i _ => hw i _ _ (h1 i)) ⟨j, Finset.mem_univ j, hs j _ _ hj⟩
  have e : ∀ w : ι → κ → ℝ, ∑ i, ∑ k, p k * w i k = ∑ k, p k * ∑ i, w i k := by
    intro w
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl (fun k _ => by rw [Finset.mul_sum])
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, e, e, hr] at h
  simp only [hz] at h
  exact lt_irrefl _ h

/-- Theorem 79.37(i),(iii): at any price nobody loses, and a supplier who chooses best does not. -/
theorem nobody_loses {κ : Type*} [Fintype κ] (u : (κ → ℝ) → ℝ → ℝ) (p x y : κ → ℝ) (m n : ℝ)
    (C : (κ → ℝ) → ℝ) (X0 X : κ → ℝ)
    (hy : ∀ z r, r + ∑ k, p k * z k ≤ m + ∑ k, p k * x k → u z r ≤ u y n)
    (hX : ∀ Z, ∑ k, p k * Z k - C Z ≤ ∑ k, p k * X k - C X) :
    u x m ≤ u y n ∧ 0 ≤ ∑ k, p k * (X k - X0 k) - (C X - C X0) := by
  refine ⟨hy x m le_rfl, ?_⟩
  have h := hX X0
  have e : ∑ k, p k * (X k - X0 k) = ∑ k, p k * X k - ∑ k, p k * X0 k := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun k _ => by ring)
  rw [e]
  linarith
end NWO

#print axioms NWO.no_better_division
#print axioms NWO.nobody_loses
