/-
Study 20, the Birch and Swinnerton-Dyer item.

The descent sequence gives rk = dim Sel - dim Sha when the p-torsion is trivial.  Since
a dimension is nonnegative, the rank is bounded above by the Selmer dimension; and if
four independent points are exhibited, the two bounds meet and the rank is determined.
The same arithmetic then forces the p-part of Sha to vanish.
-/
import Mathlib.Tactic

namespace MathR3.Study20

/-- The rank is at most the Selmer dimension. -/
theorem rank_le_selmer (rk sel sha : ℕ) (hseq : rk + sha = sel) : rk ≤ sel := by omega

/-- With a matching lower bound the rank is determined. -/
theorem rank_determined (rk sel sha : ℕ) (hseq : rk + sha = sel) (hsel : sel = 4)
    (hlow : 4 ≤ rk) : rk = 4 := by omega

/-- And then the p-part of Sha vanishes. -/
theorem sha_vanishes (rk sel sha : ℕ) (hseq : rk + sha = sel) (hsel : sel = 4)
    (hlow : 4 ≤ rk) : sha = 0 := by omega

/-- Cassels' square theorem turns a list of excluded primes into a numerical gap:
if the order is not one and no prime below eleven divides it, it is at least 121. -/
theorem cassels_gap (n q : ℕ) (hq : q.Prime) (hdvd : q ∣ n) (hsq : ∃ m, n = m * m)
    (hbig : 11 ≤ q) : 121 ≤ n := by
  obtain ⟨m, rfl⟩ := hsq
  have hqm : q ∣ m := by
    rcases (Nat.Prime.dvd_mul hq).1 hdvd with h | h <;> exact h
  obtain ⟨t, rfl⟩ := hqm
  have : 11 * 11 ≤ q * q := Nat.mul_le_mul hbig hbig
  nlinarith [Nat.one_le_iff_ne_zero.mpr (by rintro rfl; simp at hdvd : t ≠ 0)]

end MathR3.Study20
