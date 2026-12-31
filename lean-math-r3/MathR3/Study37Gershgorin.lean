/-
Study 37, the range of the twisted spectrum.

A Gershgorin disc centred at a degree with radius that degree lies inside twice the maximum
degree, so the twisted spectrum occupies the same interval as the untwisted one.
-/
import Mathlib

namespace MathR3.Study37

/-- An eigenvalue within `d` of `d`, with `d` at most `Δ`, lies in `[0, 2Δ]`. -/
theorem in_interval {lam d Δ : ℝ} (hd : 0 ≤ d) (hdΔ : d ≤ Δ)
    (hdisc : |lam - d| ≤ d) : 0 ≤ lam ∧ lam ≤ 2 * Δ := by
  rw [abs_le] at hdisc
  constructor
  · linarith [hdisc.1]
  · linarith [hdisc.2, hdΔ]

end MathR3.Study37
