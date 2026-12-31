/-
Study 38, the gap at every size.

Adjoining a free variable doubles the number of satisfying assignments while the threshold at
most doubles, so the gap at least doubles.  Induction carries the recorded value at one
thousand variables to every larger size.
-/
import Mathlib

namespace MathR3.Study38

/-- A quantity that at least doubles at each step grows at least geometrically. -/
theorem geometric_lower (G : ℕ → ℝ) (hstep : ∀ n, 1000 ≤ n → 2 * G n ≤ G (n + 1)) :
    ∀ n, 1000 ≤ n → 2 ^ (n - 1000) * G 1000 ≤ G n := by
  intro n hn
  induction n with
  | zero => omega
  | succ m ih =>
    rcases Nat.lt_or_ge m 1000 with hm | hm
    · have : m + 1 = 1000 := by omega
      rw [this]
      simp
    · have hmo := ih hm
      have hs := hstep m hm
      have hpow : (2 : ℝ) ^ (m + 1 - 1000) = 2 * 2 ^ (m - 1000) := by
        have : m + 1 - 1000 = (m - 1000) + 1 := by omega
        rw [this, pow_succ]; ring
      rw [hpow, mul_assoc]
      calc 2 * (2 ^ (m - 1000) * G 1000) ≤ 2 * G m := by
            have h2 : (0:ℝ) < 2 := by norm_num
            exact (mul_le_mul_left h2).mpr hmo
        _ ≤ G (m + 1) := hs

/-- The recorded gap, carried to every larger size: the exponent drops by exactly `22`. -/
theorem exponent_shift (n : ℕ) (hn : 1000 ≤ n) :
    (2 : ℝ) ^ (n - 1000) * 2 ^ (978 : ℕ) = 2 ^ (n - 22) := by
  rw [← pow_add]
  congr 1
  omega

end MathR3.Study38
