/- Formal proofs, fifth part: the fairest division and alliances (Theorems 79.7 and 79.8). -/
import Mathlib
open Finset

namespace NWO

/-- Theorem 79.7: if those at or below the level s have at least as much under y as under z,
the shortfall from s is smallest under y. -/
theorem fairest_level {n : ℕ} (y z : Fin n → ℝ) (s : ℝ)
    (h : ∑ i ∈ univ.filter (fun i => y i ≤ s), z i ≤ ∑ i ∈ univ.filter (fun i => y i ≤ s), y i) :
    ∑ i, max (s - y i) 0 ≤ ∑ i, max (s - z i) 0 := by
  have h1 : ∑ i, max (s - y i) 0 = ∑ i ∈ univ.filter (fun i => y i ≤ s), (s - y i) := by
    rw [Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro i _
    by_cases hi : y i ≤ s
    · rw [if_pos hi]; exact max_eq_left (by linarith)
    · rw [if_neg hi]; exact max_eq_right (by linarith [not_le.1 hi])
  have h2 : ∑ i ∈ univ.filter (fun i => y i ≤ s), (s - z i)
      ≤ ∑ i ∈ univ.filter (fun i => y i ≤ s), max (s - z i) 0 :=
    Finset.sum_le_sum fun i _ => le_max_left _ _
  have h3 : ∑ i ∈ univ.filter (fun i => y i ≤ s), max (s - z i) 0 ≤ ∑ i, max (s - z i) 0 :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) fun i _ _ => le_max_right _ _
  have h4 : ∑ i ∈ univ.filter (fun i => y i ≤ s), (s - y i)
      ≤ ∑ i ∈ univ.filter (fun i => y i ≤ s), (s - z i) := by
    rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib]; linarith
  linarith

/-- Theorem 79.7(iv): the groups become smaller in every step. -/
theorem step_smaller (F F' l l' t t' : ℝ) (h : l' < l) (h1 : F - l * t ≤ F' - l * t')
    (h2 : F' - l' * t' < F - l' * t) : t' < t := by
  have : 0 < (l - l') * (t - t') := by nlinarith
  have hl : 0 < l - l' := by linarith
  have := (mul_pos_iff_of_pos_left hl).1 this
  linarith

/-- Theorem 79.8, step 1: a cheapest cover by an additive and a submodular price is submodular. -/
theorem joined {α : Type} [DecidableEq α] (f : Finset α → ℝ) (m : α → ℝ)
    (hf : ∀ X Y, f (X ∪ Y) + f (X ∩ Y) ≤ f X + f Y)
    (A B X Y : Finset α) (hX : X ⊆ A) (hY : Y ⊆ B) :
    X ∪ Y ⊆ A ∪ B ∧ X ∩ Y ⊆ A ∩ B ∧
    (∑ i ∈ (A ∪ B) \ (X ∪ Y), m i + f (X ∪ Y)) + (∑ i ∈ (A ∩ B) \ (X ∩ Y), m i + f (X ∩ Y))
      ≤ (∑ i ∈ A \ X, m i + f X) + (∑ i ∈ B \ Y, m i + f Y) := by
  have u : X ∪ Y ⊆ A ∪ B := Finset.union_subset_union hX hY
  have v : X ∩ Y ⊆ A ∩ B := Finset.inter_subset_inter hX hY
  refine ⟨u, v, ?_⟩
  have e1 := Finset.sum_sdiff (f := m) u
  have e2 := Finset.sum_sdiff (f := m) v
  have e3 := Finset.sum_sdiff (f := m) hX
  have e4 := Finset.sum_sdiff (f := m) hY
  have a1 := Finset.sum_union_inter (s₁ := A) (s₂ := B) (f := m)
  have a2 := Finset.sum_union_inter (s₁ := X) (s₂ := Y) (f := m)
  have := hf X Y
  linarith
end NWO

#print axioms NWO.fairest_level
#print axioms NWO.step_smaller
#print axioms NWO.joined
