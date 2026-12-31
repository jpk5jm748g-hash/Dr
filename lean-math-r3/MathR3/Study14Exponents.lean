/-
Study 14, the Collatz item.

In a cycle with k odd terms the exponents are positive integers summing to S.  Those not
equal to one are at least two, so S is at least 2k minus the number of unit exponents.
That inequality is what forces more than two fifths of the steps to multiply by exactly
three halves.
-/
import Mathlib

namespace MathR3.Study14

open Finset

variable {k : ℕ}

/-- If every exponent is positive, the sum is at least `2k` less the number of exponents
equal to one. -/
theorem sum_ge (a : Fin k → ℕ) (ha : ∀ i, 1 ≤ a i) :
    2 * k ≤ (∑ i, a i) + ((univ.filter fun i => a i = 1).card) := by
  classical
  have hsplit : (∑ i ∈ univ.filter fun i => a i = 1, a i)
      + (∑ i ∈ univ.filter (fun i => ¬ (a i = 1)), a i) = ∑ i, a i :=
    Finset.sum_filter_add_sum_filter_not univ (fun i => a i = 1) a
  have h1 : (∑ i ∈ univ.filter fun i => a i = 1, a i)
      = (univ.filter fun i => a i = 1).card := by
    rw [Finset.sum_congr rfl (fun i hi => (Finset.mem_filter.mp hi).2)]
    simp
  have h2 : 2 * ((univ.filter (fun i => ¬ (a i = 1))).card)
      ≤ (∑ i ∈ univ.filter (fun i => ¬ (a i = 1)), a i) := by
    have hle : ∀ i ∈ univ.filter (fun i => ¬ (a i = 1)), 2 ≤ a i := by
      intro i hi
      have hne : ¬ (a i = 1) := (Finset.mem_filter.mp hi).2
      have := ha i
      omega
    calc 2 * ((univ.filter (fun i => ¬ (a i = 1))).card)
        = ∑ _i ∈ univ.filter (fun i => ¬ (a i = 1)), 2 := by
          rw [Finset.sum_const, smul_eq_mul, mul_comm]
      _ ≤ ∑ i ∈ univ.filter (fun i => ¬ (a i = 1)), a i := Finset.sum_le_sum hle
  have hcard : (univ.filter fun i => a i = 1).card
      + (univ.filter (fun i => ¬ (a i = 1))).card = k := by
    rw [Finset.filter_card_add_filter_neg_card_eq_card]
    simp
  calc 2 * k
      = 2 * ((univ.filter fun i => a i = 1).card
          + (univ.filter (fun i => ¬ (a i = 1))).card) := by rw [hcard]
    _ = (univ.filter fun i => a i = 1).card
          + (2 * ((univ.filter (fun i => ¬ (a i = 1))).card)
            + (univ.filter fun i => a i = 1).card) := by ring
    _ ≤ (univ.filter fun i => a i = 1).card
          + ((∑ i ∈ univ.filter (fun i => ¬ (a i = 1)), a i)
            + (univ.filter fun i => a i = 1).card) := by
          exact Nat.add_le_add_left (Nat.add_le_add_right h2 _) _
    _ = ((∑ i ∈ univ.filter fun i => a i = 1, a i)
          + (∑ i ∈ univ.filter (fun i => ¬ (a i = 1)), a i))
          + (univ.filter fun i => a i = 1).card := by rw [h1]; ring
    _ = (∑ i, a i) + ((univ.filter fun i => a i = 1).card) := by rw [hsplit]

end MathR3.Study14
