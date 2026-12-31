/-
Study 49, the layered shell.

The bending stiffness of the L-layer limit is the second moment of the layers about the
midsurface.  It evaluates to L(L²−1)/12, which vanishes exactly at one layer — the
membrane case — and grows cubically, so the crossover sits at two layers.  Both
auxiliary sums are proved here, so the file relies on nothing beyond the basics.
-/
import Mathlib

namespace MathR3.Study49

open Finset

/-- Gauss's sum over `range L`. -/
theorem sum_id (L : ℕ) : (∑ j ∈ range L, (j : ℚ)) = (L : ℚ) * ((L : ℚ) - 1) / 2 := by
  induction L with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

/-- The sum of squares over `range L`. -/
theorem sum_sq (L : ℕ) :
    (∑ j ∈ range L, (j : ℚ) ^ 2) = ((L : ℚ) - 1) * (L : ℚ) * (2 * (L : ℚ) - 1) / 6 := by
  induction L with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

/-- The second moment of `L` layers about their midpoint. -/
theorem stiffness (L : ℕ) :
    (∑ j ∈ range L, ((j : ℚ) - ((L : ℚ) - 1) / 2) ^ 2)
      = (L : ℚ) * ((L : ℚ) ^ 2 - 1) / 12 := by
  have hrw : ∀ j : ℕ, ((j : ℚ) - ((L : ℚ) - 1) / 2) ^ 2
      = ((j : ℚ) ^ 2 + (((L : ℚ) - 1) / 2) ^ 2) - ((L : ℚ) - 1) * (j : ℚ) := by
    intro j; ring
  calc (∑ j ∈ range L, ((j : ℚ) - ((L : ℚ) - 1) / 2) ^ 2)
      = ∑ j ∈ range L, (((j : ℚ) ^ 2 + (((L : ℚ) - 1) / 2) ^ 2) - ((L : ℚ) - 1) * (j : ℚ)) := by
        exact Finset.sum_congr rfl (fun j _ => hrw j)
    _ = ((∑ j ∈ range L, (j : ℚ) ^ 2) + (L : ℚ) * (((L : ℚ) - 1) / 2) ^ 2)
          - ((L : ℚ) - 1) * (∑ j ∈ range L, (j : ℚ)) := by
        rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
          Finset.card_range, ← Finset.mul_sum, nsmul_eq_mul]
    _ = (L : ℚ) * ((L : ℚ) ^ 2 - 1) / 12 := by
        rw [sum_sq, sum_id]; ring

/-- The values at the first five layer counts: zero at one layer, then one half, two,
five and ten. -/
theorem table :
    ((1:ℚ) * (1 ^ 2 - 1) / 12 = 0) ∧ ((2:ℚ) * (2 ^ 2 - 1) / 12 = 1/2) ∧
    ((3:ℚ) * (3 ^ 2 - 1) / 12 = 2) ∧ ((4:ℚ) * (4 ^ 2 - 1) / 12 = 5) ∧
    ((5:ℚ) * (5 ^ 2 - 1) / 12 = 10) :=
  ⟨by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

end MathR3.Study49
