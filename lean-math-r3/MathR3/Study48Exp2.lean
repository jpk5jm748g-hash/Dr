import Mathlib
/-! Study 48, pass 91: the two scaling relations determine the third exponent, and the
growth exponent is a strictly increasing function of the roughness exponent. -/
namespace MathR3.Study48Exp2

theorem beta_of_chi (chi z beta : ℝ) (h1 : chi + z = 2) (hz : z ≠ 0)
    (h2 : beta = chi / z) : beta = chi / (2 - chi) := by
  have : z = 2 - chi := by linarith
  rw [h2, this]

theorem beta_strictMono {x y : ℝ} (hx : 0 < x) (hy : y < 2) (hxy : x < y) :
    x / (2 - x) < y / (2 - y) := by
  have h2x : 0 < 2 - x := by linarith
  have h2y : 0 < 2 - y := by linarith
  rw [div_lt_div_iff₀ h2x h2y]
  nlinarith

end MathR3.Study48Exp2
