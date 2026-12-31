/-
Study 49, the layered shell.

The bending stiffness of the L-layer limit is the second moment of the layers about
the midsurface.  Evaluating it gives L(L²−1)/12, which vanishes exactly at one layer —
the membrane case — and grows cubically.  The crossover therefore sits at two layers.
Both auxiliary sums are proved here from scratch so that nothing outside the file is
relied on.
-/
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Tactic

namespace MathR3.Study49

open Finset

/-- Gauss's sum, over the rationals. -/
theorem sum_id (L : ℕ) : (∑ j ∈ range (L + 1), (j : ℚ)) = (L : ℚ) * (L + 1) / 2 := by
  induction L with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

/-- The sum of squares, over the rationals. -/
theorem sum_sq (L : ℕ) :
    (∑ j ∈ range (L + 1), (j : ℚ) ^ 2) = (L : ℚ) * (L + 1) * (2 * L + 1) / 6 := by
  induction L with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

/-- The second moment of `L` equally spaced layers about their midpoint. -/
theorem second_moment (L : ℕ) :
    (∑ j ∈ range (L + 1), ((j : ℚ) - (L + 1) / 2) ^ 2)
      = (L : ℚ) * ((L : ℚ) + 1) * ((L : ℚ) + 2) / 12 := by
  have expand : (∑ j ∈ range (L + 1), ((j : ℚ) - (L + 1) / 2) ^ 2)
      = (∑ j ∈ range (L + 1), (j : ℚ) ^ 2)
        - (L + 1) * (∑ j ∈ range (L + 1), (j : ℚ))
        + (L + 1) * ((L : ℚ) + 1) ^ 2 / 4 := by
    rw [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    · apply Finset.sum_congr rfl
      intro x _
      ring
    all_goals simp [Finset.sum_const, Finset.card_range]
  rw [expand, sum_sq, sum_id]
  push_cast
  ring

/-- Shifting the index so that the layers are `1,…,L`: the stiffness is `L(L²−1)/12`. -/
theorem stiffness (L : ℕ) (hL : 1 ≤ L) :
    (∑ j ∈ Finset.Icc 1 L, ((j : ℚ) - ((L : ℚ) + 1) / 2) ^ 2)
      = (L : ℚ) * ((L : ℚ) ^ 2 - 1) / 12 := by
  have hr : Finset.Icc 1 L = Finset.range (L + 1) \ {0} := by
    ext x; simp [Finset.mem_Icc, Finset.mem_range, Nat.lt_succ_iff]; omega
  have h0 : ((0 : ℕ) : ℚ) - ((L : ℚ) + 1) / 2 = -(((L : ℚ) + 1) / 2) := by push_cast; ring
  rw [hr, Finset.sum_sdiff_eq_sub (by simp)]
  rw [second_moment L]
  simp only [Finset.sum_singleton, h0]
  push_cast
  ring

/-- The values at the first five layer counts: zero at one layer, then one half, two,
five and ten. -/
theorem table :
    ((1:ℚ) * (1 ^ 2 - 1) / 12 = 0) ∧ ((2:ℚ) * (2 ^ 2 - 1) / 12 = 1/2) ∧
    ((3:ℚ) * (3 ^ 2 - 1) / 12 = 2) ∧ ((4:ℚ) * (4 ^ 2 - 1) / 12 = 5) ∧
    ((5:ℚ) * (5 ^ 2 - 1) / 12 = 10) :=
  ⟨by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

end MathR3.Study49
