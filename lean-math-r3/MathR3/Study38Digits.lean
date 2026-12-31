import Mathlib
/-! Study 38, pass 91: the recorded gap `2 ^ 978` has exactly 295 decimal digits. -/
namespace MathR3.Study38Digits

theorem digits_two_pow_978 : (Nat.digits 10 (2 ^ 978)).length = 295 := by
  norm_num [Nat.log]

end MathR3.Study38Digits
