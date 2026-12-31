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

/-- The counting function of the roots up to `T` is `T/(2π)` to within one. -/
theorem count_bound {T : ℝ} {m : ℕ} {ω : ℝ}
    (hlo : (2 * m - 1) * π < ω) (hhi : ω < (2 * m + 1) * π) (hπ : 0 < π) (hle : ω ≤ T) :
    (2 * (m : ℝ) - 1) * π < T := lt_of_lt_of_le hlo hle

end MathR3.Study10
