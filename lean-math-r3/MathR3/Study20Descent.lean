/-
Study 20, the Birch and Swinnerton-Dyer item.

The descent sequence gives rk + dim Sha = dim Sel when the p-torsion is trivial.  A
dimension is nonnegative, so the rank is bounded above by the Selmer dimension; against a
matching lower bound the rank is determined, and the same arithmetic forces the p-part of
Sha to vanish.
-/
import Mathlib

namespace MathR3.Study20

/-- The rank is at most the Selmer dimension. -/
theorem rank_le_selmer (rk sel sha : ℕ) (hseq : rk + sha = sel) : rk ≤ sel := by omega

/-- With a matching lower bound the rank is determined. -/
theorem rank_determined (rk sel sha : ℕ) (hseq : rk + sha = sel) (hsel : sel = 4)
    (hlow : 4 ≤ rk) : rk = 4 := by omega

/-- And then the p-part of Sha vanishes. -/
theorem sha_vanishes (rk sel sha : ℕ) (hseq : rk + sha = sel) (hsel : sel = 4)
    (hlow : 4 ≤ rk) : sha = 0 := by omega

/-- Cassels' square theorem turns a list of excluded primes into a numerical gap: a
square which is not one and has no prime factor below eleven is at least `121`. -/
theorem cassels_gap (m q : ℕ) (hq : 11 ≤ q) (hdvd : q ∣ m) (hm : m ≠ 0) :
    121 ≤ m * m := by
  obtain ⟨t, rfl⟩ := hdvd
  have ht : 1 ≤ t := Nat.one_le_iff_ne_zero.mpr (by rintro rfl; simp at hm)
  have h1 : 11 ≤ q * t := le_trans hq (Nat.le_mul_of_pos_right q ht)
  calc 121 = 11 * 11 := by norm_num
    _ ≤ (q * t) * (q * t) := Nat.mul_le_mul h1 h1

end MathR3.Study20
