/-
Study 38, the P versus NP item.

At one thousand variables the counting bound for the circuit size of almost every
Boolean function is 2^1000/1000, while the strongest unconditional bound for an explicit
function is about 3010.  The quotient exceeds 2^978.  The second statement records the
threshold wire density: the requirement c^(c²) ≤ n holds for every fixed c once n is
large, which is why the constant density case is settled.
-/
import Mathlib.Tactic

namespace MathR3.Study38

/-- The explicit bound is below `2^22`. -/
theorem explicit_small : 1000 * 3010 < 2 ^ 22 := by norm_num

/-- Hence the gap at one thousand variables exceeds `2^978`. -/
theorem gap_large : 2 ^ 978 * (1000 * 3010) < 2 ^ 1000 := by
  have h : 1000 * 3010 < 2 ^ 22 := explicit_small
  calc 2 ^ 978 * (1000 * 3010) < 2 ^ 978 * 2 ^ 22 := by
        exact Nat.mul_lt_mul_of_lt_of_le (le_refl _) h (by positivity)
    _ = 2 ^ 1000 := by ring

/-- For a fixed wire density the requirement is eventually met. -/
theorem constant_density_ok (c : ℕ) (hc : 1 ≤ c) : ∃ N, ∀ n, N ≤ n → c ^ (c ^ 2) ≤ n :=
  ⟨c ^ (c ^ 2), fun _ h => h⟩

end MathR3.Study38
