import Mathlib
namespace NWO

/-- Theorem 79.40(vi): a cost of `R` for each unit of all use that falls on the units used in the busiest hours, of which
the part `τ` lies in the dear hours, changes the difference between dear and other hours by `R (τ - s) / (s (1 - s))`. -/
theorem busiest_hours (R s τ : ℝ) (h0 : 0 < s) (h1 : s < 1) :
    R * τ / s - R * (1 - τ) / (1 - s) = R * (τ - s) / (s * (1 - s)) := by
  have a : s ≠ 0 := ne_of_gt h0
  have b : (1 - s) ≠ 0 := by linarith
  field_simp
  ring

/-- So the difference grows exactly if more than the share `s` of the busiest use lies in the dear hours. -/
theorem busiest_hours_iff (R s τ : ℝ) (hR : 0 < R) (h0 : 0 < s) (h1 : s < 1) :
    0 < R * τ / s - R * (1 - τ) / (1 - s) ↔ s < τ := by
  rw [busiest_hours R s τ h0 h1]
  have hp : 0 < s * (1 - s) := mul_pos h0 (by linarith)
  constructor
  · intro h
    have h2 : 0 < R * (τ - s) := by
      have := mul_pos h hp
      rwa [div_mul_cancel₀ _ (ne_of_gt hp)] at this
    have h3 : 0 < τ - s := by
      by_contra hn
      have hn' : τ - s ≤ 0 := not_lt.mp hn
      have := mul_nonpos_of_nonneg_of_nonpos hR.le hn'
      linarith
    linarith
  · intro h
    exact div_pos (mul_pos hR (by linarith)) hp

end NWO
