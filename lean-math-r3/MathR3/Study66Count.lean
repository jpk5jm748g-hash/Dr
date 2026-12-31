import Mathlib
/-! Study 66, pass 91: an unlabelled compression scheme on a shattered set of size `d`
needs size `d`, because the subsets of size at most `s` first reach `2 ^ d` at `s = d`. -/
namespace MathR3.Study66Count

theorem sum_choose_eq (d : ℕ) :
    (∑ j ∈ Finset.range (d + 1), Nat.choose d j) = 2 ^ d :=
  Nat.sum_range_choose d

theorem sum_lt_of_lt (d s : ℕ) (h : s < d) :
    (∑ j ∈ Finset.range (s + 1), Nat.choose d j) < 2 ^ d := by
  rw [← sum_choose_eq d]
  refine Finset.sum_lt_sum_of_subset
    (Finset.range_subset.mpr (by omega)) (i := d) (by simp) (by omega) ?_ ?_
  · exact Nat.choose_pos le_rfl
  · intro k _ _
    exact Nat.zero_le _

end MathR3.Study66Count
