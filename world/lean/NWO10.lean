/- Formal proofs, tenth part: sharing among friends and three partners in a ring (79.25, 79.26). -/
import Mathlib
open Finset

namespace NWO

/-- Theorem 79.25(i), for given news: contributions with the sum zero that meet both bounds
exist if and only if the greater bounds have a sum of at most zero. -/
theorem sharing_iff {n : ℕ} (hn : 0 < n) (a κ : Fin n → ℝ) :
    (∃ τ : Fin n → ℝ, ∑ i, τ i = 0 ∧ ∀ i, a i ≤ τ i ∧ - κ i ≤ τ i)
      ↔ ∑ i, max (a i) (- κ i) ≤ 0 := by
  constructor
  · rintro ⟨τ, h0, h⟩
    calc ∑ i, max (a i) (- κ i) ≤ ∑ i, τ i :=
          Finset.sum_le_sum fun i _ => max_le (h i).1 (h i).2
      _ = 0 := h0
  · intro h
    refine ⟨fun i => max (a i) (- κ i) + (if i = ⟨0, hn⟩ then -(∑ j, max (a j) (- κ j)) else 0),
      ?_, ?_⟩
    · rw [Finset.sum_add_distrib, Finset.sum_ite_eq' univ (⟨0, hn⟩ : Fin n)]
      simp
    · intro i
      have h1 := le_max_left (a i) (- κ i)
      have h2 := le_max_right (a i) (- κ i)
      by_cases hi : i = ⟨0, hn⟩
      · simp only [if_pos hi]; constructor <;> linarith
      · simp only [if_neg hi]; constructor <;> linarith

/-- Theorem 79.26(ii) for three persons: single persons, a person and a pair, or the ring. -/
theorem three_partners (r1 r2 r3 r12 r13 r23 : ℝ) :
    (∃ t1 t2 t3 : ℝ, t1 + t2 + t3 = 0 ∧ r1 ≤ t1 ∧ r2 ≤ t2 ∧ r3 ≤ t3 ∧
      r12 ≤ t1 + t2 ∧ r13 ≤ t1 + t3 ∧ r23 ≤ t2 + t3) ↔
    (r1 + r2 + r3 ≤ 0 ∧ r1 + r23 ≤ 0 ∧ r2 + r13 ≤ 0 ∧ r3 + r12 ≤ 0 ∧ r12 + r13 + r23 ≤ 0) := by
  constructor
  · rintro ⟨t1, t2, t3, h0, h1, h2, h3, h12, h13, h23⟩
    refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith
  · rintro ⟨h, h1, h2, h3, hr⟩
    -- t1 lies between max r1 and -r23, and so on: boxes [r1,-r23], [r2,-r13], [r3,-r12]
    have b1 : r1 ≤ - r23 := by linarith
    have b2 : r2 ≤ - r13 := by linarith
    have b3 : r3 ≤ - r12 := by linarith
    by_cases c1 : 0 ≤ - r23 + r2 + r3
    · exact ⟨-(r2 + r3), r2, r3, by ring, by linarith, by linarith, by linarith,
        by linarith, by linarith, by linarith⟩
    · push_neg at c1
      by_cases c2 : 0 ≤ - r23 - r13 + r3
      · exact ⟨- r23, r23 - r3, r3, by ring, by linarith, by linarith, by linarith,
          by linarith, by linarith, by linarith⟩
      · push_neg at c2
        exact ⟨- r23, - r13, r23 + r13, by ring, by linarith, by linarith, by linarith,
          by linarith, by linarith, by linarith⟩
end NWO

#print axioms NWO.sharing_iff
#print axioms NWO.three_partners
