/-
Studies 13 and 36.

Both rest on the same elementary step: in a finite family whose terms sum to T, some
term is at least the average.  In Study 13 it bounds the least prime factor of the
square part of an odd perfect number; in Study 36 it forces a nonadjacent pair into the
neighbourhood of a vertex of degree six.
-/
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace MathR3.Study13

open Finset

/-- Some term of a finite sum is at least the average. -/
theorem exists_ge_average {α : Type*} (s : Finset α) (hs : s.Nonempty) (f : α → ℝ) :
    ∃ i ∈ s, (∑ j ∈ s, f j) / (s.card : ℝ) ≤ f i := by
  have hc : (0 : ℝ) < (s.card : ℝ) := by exact_mod_cast Finset.card_pos.mpr hs
  by_contra hcon
  push_neg at hcon
  have hlt : ∑ j ∈ s, f j < ∑ _j ∈ s, (∑ j ∈ s, f j) / (s.card : ℝ) := by
    refine Finset.sum_lt_sum_of_nonempty hs ?_
    intro i hi
    exact hcon i hi
  rw [Finset.sum_const, nsmul_eq_mul, mul_div_cancel₀ _ (ne_of_gt hc)] at hlt
  exact lt_irrefl _ hlt

/-- The bound in the form used for the least prime factor: if `k` terms, each at most
`g q`, sum to `T`, then the largest value of `g` on the family is at least `T / k`. -/
theorem average_bound {α : Type*} (s : Finset α) (hs : s.Nonempty) (g : α → ℝ)
    (T : ℝ) (hT : ∑ j ∈ s, g j = T) :
    ∃ i ∈ s, T / (s.card : ℝ) ≤ g i := by
  obtain ⟨i, hi, h⟩ := exists_ge_average s hs g
  exact ⟨i, hi, by rwa [hT] at h⟩

end MathR3.Study13
