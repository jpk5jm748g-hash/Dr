import Mathlib
open Real
namespace FreeEnergy

/-- J.135 (b): a passive mode lowers the stiffness by at most the field term. -/
theorem passive_bound (b c M : ℝ) (hM : 0 < M) (h : b ^ 2 ≤ c * M) : b ^ 2 / M ≤ c := by
  rwa [div_le_iff₀ hM]

/-- J.135 (b): no window for a passive mode. -/
theorem passive_closed (K w x : ℝ) (hK : w < K) (h : x ≤ 2 * w) : 0 < K + w - x := by linarith

/-- J.136 (a): coupling of the magnetization to the modulus in equilibrium. -/
theorem magnet_coupling (n A Z S2 sn : ℝ) (h : 1 / 2 * A * S2 + Z * sn = 0) :
    n * (Z * sn) = -(n / 2 * A * S2) := by linear_combination n * h

/-- J.136 (b): the window below the switching field. -/
theorem switch_window (s D b : ℝ) (hD : 0 < D) : s * D - b ^ 2 < 0 ↔ s < b ^ 2 / D := by
  rw [lt_div_iff₀ hD, sub_neg]

/-- J.136 (d): barrier of the cubic at its top x = 2 s / c. -/
theorem cubic_barrier (s c : ℝ) (hc : c ≠ 0) :
    1 / 2 * s * (2 * s / c) ^ 2 - c / 6 * (2 * s / c) ^ 3 = 2 * s ^ 3 / (3 * c ^ 2) := by
  field_simp; ring

/-- J.136 (d): the value for the third derivative 3 A / 2. -/
theorem barrier_value (s A : ℝ) (hA : A ≠ 0) :
    2 * s ^ 3 / (3 * (3 / 2 * A) ^ 2) = 8 / 27 * (s ^ 3 / A ^ 2) := by
  field_simp; ring

/-- J.137 (b), (c): the least numbers of neutral fermion fields. -/
theorem neutral_content (N : ℕ) :
    ((0 : ℝ) < 12 + 4 * N - 40 → 8 ≤ N) ∧ ((17.92 : ℝ) < 12 + 4 * N - 40 → 12 ≤ N) := by
  constructor
  · intro h
    have : (7 : ℝ) < N := by linarith
    exact_mod_cast this
  · intro h
    have : (11 : ℝ) < N := by linarith
    exact_mod_cast this

/-- J.137, Step 3: without a positive coefficient there is no minimum in (0,1]. -/
theorem no_minimum (al ta be r : ℝ) (hr : 0 < r) (h1 : r ≤ 1) (hal : 0 ≤ al) (hb : be ≤ 0)
    (h : al + 2 * ta < 0) : al * r ^ 5 + 2 * ta * r ^ 4 + 6 * be < 0 := by
  have h4 : 0 < r ^ 4 := by positivity
  have h5 : al * r ≤ al := by nlinarith
  have : al * r ^ 5 + 2 * ta * r ^ 4 = (al * r + 2 * ta) * r ^ 4 := by ring
  rw [this]
  have : (al * r + 2 * ta) * r ^ 4 < 0 := mul_neg_of_neg_of_pos (by linarith) h4
  linarith

end FreeEnergy
