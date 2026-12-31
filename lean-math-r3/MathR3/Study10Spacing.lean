/-
Study 10, the counting law.

Each interval between consecutive poles of the tangent carries exactly one root of the branch
equation, so the roots interlace the poles.  Two consequences are pure interval arithmetic:
the roots are strictly increasing, and consecutive roots are closer than four periods.
-/
import Mathlib

namespace MathR3.Study10

open Real

/-- Roots in consecutive pole intervals are strictly increasing. -/
theorem roots_strictMono {m : ℕ} {a b : ℝ}
    (ha : a < (2 * m + 1) * π) (hb : (2 * m + 1) * π < b) : a < b :=
  lt_trans ha hb

/-- Consecutive roots are separated by less than four periods. -/
theorem gap_lt {m : ℕ} {a b : ℝ}
    (ha : (2 * m - 1) * π < a) (hb : b < (2 * m + 3) * π) : b - a < 4 * π := by
  nlinarith [ha, hb]

/-- A root below `T` forces its index below `T/(2π) + 1/2`, which is the counting law. -/
theorem index_bound {T : ℝ} {m : ℕ} {ω : ℝ}
    (hlo : (2 * m - 1) * π < ω) (hπ : 0 < π) (hle : ω ≤ T) :
    (m : ℝ) < T / (2 * π) + 1 / 2 := by
  have h : (2 * (m : ℝ) - 1) * π < T := lt_of_lt_of_le hlo hle
  have h2π : (0 : ℝ) < 2 * π := by linarith
  have hre : ((m : ℝ) - 1 / 2) * (2 * π) = (2 * (m : ℝ) - 1) * π := by ring
  have key : ((m : ℝ) - 1 / 2) * (2 * π) < T := by rw [hre]; exact h
  have hdiv : (m : ℝ) - 1 / 2 < T / (2 * π) := (lt_div_iff₀ h2π).mpr key
  linarith [hdiv]

end MathR3.Study10
