import Mathlib
/-! Study 71, pass 91: the only decrease of the quotient is the first step, of size
exactly four ninths. -/
namespace MathR3.Study71Dip

noncomputable def Q (n : ℚ) : ℚ := 16 * n ^ 3 / ((3 * n - 2) * (n + 1) ^ 2)

theorem Q_one : Q 1 = 4 := by norm_num [Q]

theorem Q_two : Q 2 = 32 / 9 := by norm_num [Q]

theorem dip : Q 1 - Q 2 = 4 / 9 := by
  rw [Q_one, Q_two]; norm_num

end MathR3.Study71Dip
