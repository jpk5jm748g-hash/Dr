/-
Study 14, the fraction of unit exponents.

The counting inequality divides through: once the exponent sum per odd term is bounded, a
definite fraction of the exponents equals one.
-/
import Mathlib

namespace MathR3.Study14

/-- Dividing the counting inequality by `k`. -/
theorem fraction_ge {k k₁ S : ℕ} (hk : 0 < k) (h : 2 * k ≤ S + k₁) :
    (2 : ℝ) - (S : ℝ) / k ≤ (k₁ : ℝ) / k := by
  have hkpos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast hk
  rw [sub_le_iff_le_add, div_add_div_same, le_div_iff₀ hkpos]
  have : ((2 * k : ℕ) : ℝ) ≤ ((S + k₁ : ℕ) : ℝ) := by exact_mod_cast h
  push_cast at this
  linarith [this]

/-- With the exponent sum per term below two, the fraction is strictly positive. -/
theorem fraction_pos {k k₁ S : ℕ} (hk : 0 < k) (h : 2 * k ≤ S + k₁) (hS : S < 2 * k) :
    0 < (k₁ : ℝ) / k := by
  have hkpos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast hk
  have h1 : 0 < k₁ := by omega
  have : (0 : ℝ) < (k₁ : ℝ) := by exact_mod_cast h1
  positivity

end MathR3.Study14
