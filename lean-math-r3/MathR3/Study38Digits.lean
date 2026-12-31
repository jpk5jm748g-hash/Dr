import Mathlib
/-! Study 38, pass 91: the recorded gap `2 ^ 978` lies between `10 ^ 294` and
`10 ^ 295`, so it has exactly 295 decimal digits. -/
namespace MathR3.Study38Digits

theorem bracket : 10 ^ 294 ≤ 2 ^ 978 ∧ 2 ^ 978 < 10 ^ 295 := by
  constructor <;> norm_num

theorem log_eq : Nat.log 10 (2 ^ 978) = 294 :=
  Nat.log_eq_of_pow_le_of_lt_pow bracket.1 bracket.2

theorem digit_count : (Nat.digits 10 (2 ^ 978)).length = 295 := by
  rw [Nat.digits_len 10 _ (by norm_num) (by positivity), log_eq]

end MathR3.Study38Digits
