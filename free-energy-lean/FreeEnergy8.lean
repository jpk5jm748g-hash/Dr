import Mathlib
open Real
namespace FreeEnergy

/-- J.128 (a): charge and lepton number of the mode. -/
theorem mode_numbers (Q L : ℤ) (hQ : -Q + 2 * (-1) = 0) (hL : -L + 2 * 1 = 0) : Q = -2 ∧ L = 2 := by
  omega

/-- J.129 (a): momentum on the circle for charge two and an antiperiodic field. -/
theorem circle_momentum (th R : ℝ) (hR : R ≠ 0) :
    (-1 + 1 / 2 + th / π) / R = (th - π / 2) / (π * R) := by
  have := Real.pi_ne_zero
  field_simp; ring

/-- J.129 (b): the window of the gate. -/
theorem window_iff (d y R : ℝ) (hy : 0 ≤ y) (hR : 0 < R) :
    (d / (π * R)) ^ 2 < (2 * y) ^ 2 * ((1 / R) ^ 2 / (4 * π ^ 2)) ↔ |d| < y := by
  have hp := Real.pi_pos
  have e : (2 * y) ^ 2 * ((1 / R) ^ 2 / (4 * π ^ 2)) = (y / (π * R)) ^ 2 := by field_simp; ring
  rw [e, sq_lt_sq, abs_div, abs_div, abs_of_nonneg hy,
    div_lt_div_iff_of_pos_right (abs_pos.mpr (by positivity))]

/-- J.129 (c): the leading term of the release. -/
theorem release_term (d y R : ℝ) (hd : d ≠ 0) (hR : R ≠ 0) :
    (2 * y) ^ 2 * (1 / (3 * π ^ 2 * R ^ 3)) ^ 2 / (4 * (d / (π * R)) ^ 2)
      = y ^ 2 / (9 * π ^ 2 * d ^ 2) / R ^ 4 := by
  have := Real.pi_ne_zero
  field_simp; ring

/-- J.129 (d): the mode keeps a positive mass at the raw state. -/
theorem raw_mass (y : ℝ) (hy : 0 ≤ y) (h : y < π / 2) : 0 < 1 / 4 - y ^ 2 / π ^ 2 := by
  have hp := Real.pi_pos
  have : y ^ 2 / π ^ 2 < 1 / 4 := by
    rw [div_lt_iff₀ (by positivity)]; nlinarith
  linarith

/-- J.130 (a): the curvature of the raw state stays positive with the new field. -/
theorem raw_valley (s : ℝ) (hs : 0 < s) :
    (8 - 12 * (1 / 3 : ℝ) ^ 2) * s - 2 * 4 * (3 / 4) * s = 2 / 3 * s ∧
      0 < (8 - 12 * (1 / 3 : ℝ) ^ 2) * s - 2 * 4 * (3 / 4) * s := by
  constructor
  · ring
  · nlinarith

/-- J.130 (c), (e): the drop is larger than the cost of the way. -/
theorem drop_beats_cost (u : ℝ) (hu : 0 < u) :
    0 < 9.06e-4 * u - 1.29e-4 * u ∧ 7 * (1.29e-4 * u) < 9.06e-4 * u := by
  constructor <;> nlinarith

/-- J.130 (d): the release exceeds the cost inside 0.66 y (pi between 3.14 and 3.15). -/
theorem release_beats (y d p : ℝ) (hd : 0 < d) (hy : 0 < y) (h : d ≤ 0.66 * y)
    (h1 : 3.14 < p) (h2 : p < 3.15) :
    1 / (4 * p ^ 2) + 5e-4 < y ^ 2 / (9 * p ^ 2 * d ^ 2) := by
  have hp : 0 < p := by linarith
  have hd2 : d ^ 2 ≤ 0.4356 * y ^ 2 := by nlinarith
  have hp2 : p ^ 2 < 9.9225 := by nlinarith
  have a : 1 / (4 * p ^ 2) + 5e-4 = (1 + 2e-3 * p ^ 2) / (4 * p ^ 2) := by field_simp; ring
  rw [a, div_lt_div_iff₀ (by positivity) (by positivity)]
  have k : (1 + 2e-3 * p ^ 2) * (9 * d ^ 2) < y ^ 2 * 4 := by
    have b1 : 1 + 2e-3 * p ^ 2 < 1.02 := by linarith
    have b2 : 9 * d ^ 2 ≤ 3.9204 * y ^ 2 := by linarith
    have b3 : 0 < y ^ 2 := by positivity
    nlinarith [mul_pos hd hd]
  nlinarith [mul_lt_mul_of_pos_right k (by positivity : (0 : ℝ) < p ^ 2)]

/-- J.131: the work of the drive is at least the rise of the energy. -/
theorem drive_work (u0 u1 w diss : ℝ) (h : w = u1 - u0 + diss) (hd : 0 ≤ diss) (h0 : u0 = 0) :
    u1 ≤ w := by linarith

end FreeEnergy
