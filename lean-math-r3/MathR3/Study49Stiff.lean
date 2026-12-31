import Mathlib
/-! Study 49, pass 91: the bending coefficient `L (L ^ 2 - 1) / 12` vanishes at one
layer and first takes the value one half at two layers. -/
namespace MathR3.Study49Stiff

noncomputable def stiff (L : ℚ) : ℚ := L * (L ^ 2 - 1) / 12

theorem stiff_one : stiff 1 = 0 := by norm_num [stiff]

theorem stiff_two : stiff 2 = 1 / 2 := by norm_num [stiff]

theorem stiff_factor (L : ℚ) : stiff L = L * (L - 1) * (L + 1) / 12 := by
  unfold stiff; ring

end MathR3.Study49Stiff
