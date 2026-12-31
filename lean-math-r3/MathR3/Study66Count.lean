import Mathlib
/-! Study 66, pass 91: an unlabelled compression scheme on a shattered set of size `d`
needs size `d`: the subsets of size at most `s` number fewer than `2 ^ d` whenever
`s < d`, and reach `2 ^ d` exactly at `s = d`. -/
namespace MathR3.Study66Count

theorem sum_choose_eq (d : ℕ) :
    (∑ j ∈ Finset.range (d + 1), Nat.choose d j) = 2 ^ d :=
  Nat.sum_range_choose d

theorem sum_lt_of_lt (d s : ℕ) (h : s < d) :
    (∑ j ∈ Finset.range (s + 1), Nat.choose d j) < 2 ^ d := by
  rw [← sum_choose_eq d]
  have hsub : Finset.range (s + 1) ⊆ Finset.range (d + 1) :=
    Finset.range_subset.mpr (by omega)
  have hi : d ∈ Finset.range (d + 1) := Finset.self_mem_range_succ d
  have hni : d ∉ Finset.range (s + 1) := by simp; omega
  exact Finset.sum_lt_sum_of_subset hsub hi hni (Nat.choose_pos le_rfl)
    (fun j _ _ => Nat.zero_le _)

end MathR3.Study66Count
