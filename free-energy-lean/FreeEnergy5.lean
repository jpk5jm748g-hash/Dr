/-
Free Energy: Magnetic Engine and Power Sources (Jaejun Han)
Machine-checked core of the proofs, fifth part: links of Section J.29.
-/
import Mathlib

open Real Filter Topology

namespace FreeEnergy

/-! ## 19. Constrained kernel (Theorem J.111) -/

section constraint
variable {A : Type*} [Ring A] [StarRing A] [Algebra ℝ A]

/-- J.111 a: a covariant operator keeps the constraint. -/
theorem constraint_kept (H G M f : A) (hH : star H = H) (hM : star M = M) (hG : H * G = G * M)
    (hf : star G * f = 0) : star G * (H * f) = 0 := by
  have h : star G * H = M * star G := by
    have := congrArg star hG
    rw [star_mul, star_mul, hH, hM] at this
    exact this
  rw [← mul_assoc, h, mul_assoc, hf, mul_zero]

/-- J.111 a: without the constraint the operator is the same on constrained fields. -/
theorem extension_agrees (H G f : A) (a : ℝ) (hf : star G * f = 0) :
    (H + a • (G * star G)) * f = H * f := by
  rw [add_mul, smul_mul_assoc, mul_assoc, hf, mul_zero, smul_zero, add_zero]

/-- J.111 c: the added spectrum sits on the gauge directions. -/
theorem extension_on_gauge (H G M v : A) (a : ℝ) (hG : H * G = G * M) :
    (H + a • (G * star G)) * (G * v) = G * ((M + a • (star G * G)) * v) := by
  have h : (H + a • (G * star G)) * (G * v) = (H * G) * v + a • (G * star G * (G * v)) := by
    rw [add_mul, smul_mul_assoc, mul_assoc H]
  rw [h, hG]
  simp only [add_mul, mul_add, mul_assoc, smul_mul_assoc, mul_smul_comm]

end constraint

/-! ## 20. Finite section and two modes (Theorems J.112 and J.113) -/

/-- J.112: least energy of a section with the boundary correction. -/
theorem section_bound (E sq M2 n fl aint corr : ℝ) (hs : 0 ≤ sq)
    (hE : E = sq + M2 * fl + (M2 * aint + corr)) (hd : fl = 2 * π * n - aint) :
    2 * π * n * M2 - |corr| ≤ E := by
  rw [hE, hd]
  nlinarith [neg_abs_le corr]

/-- J.113 b: beat of the two modes. -/
theorem beat (wp wm t : ℝ) :
    1 / 2 * (cos (wp * t) + cos (wm * t)) = cos ((wm + wp) / 2 * t) * cos ((wm - wp) / 2 * t) := by
  rw [cos_add_cos]
  have h1 : (wp * t + wm * t) / 2 = (wm + wp) / 2 * t := by ring
  have h2 : (wp * t - wm * t) / 2 = -((wm - wp) / 2 * t) := by ring
  rw [h1, h2, cos_neg]
  ring

/-- J.113 b: after the exchange time the first circuit has no charge. -/
theorem exchange_complete (q0 wp wm : ℝ) (h : wp < wm) :
    q0 / 2 * (cos (wp * (π / (wm - wp))) + cos (wm * (π / (wm - wp)))) = 0 := by
  have hne : wm - wp ≠ 0 := by linarith
  have h1 := beat wp wm (π / (wm - wp))
  have h2 : (wm - wp) / 2 * (π / (wm - wp)) = π / 2 := by field_simp
  rw [h2, cos_pi_div_two, mul_zero] at h1
  linear_combination q0 * h1

/-- J.113 a: the two normal frequencies. -/
theorem normal_frequencies (w0 k : ℝ) (h0 : 0 < 1 + k) :
    (w0 / sqrt (1 + k)) ^ 2 * (1 + k) = w0 ^ 2 := by
  rw [div_pow, sq_sqrt h0.le]
  field_simp

/-! ## 21. Level and one day (Proposition J.114, Theorem J.115) -/

/-- J.114: three equal signs and a half-integer bare level give a nonzero integer. -/
theorem level_nonzero (k0 : ℚ) (h : k0 = 1 / 2 ∨ k0 = -1 / 2) :
    k0 + 3 / 2 = 2 ∨ k0 + 3 / 2 = 1 := by
  rcases h with h | h <;> rw [h] <;> norm_num

/-- J.115 a: three phases take a constant power. -/
theorem three_phase (x : ℝ) :
    sin x ^ 2 + sin (x - 2 * π / 3) ^ 2 + sin (x - 4 * π / 3) ^ 2 = 3 / 2 := by
  have h1 : cos (2 * π / 3) = -1 / 2 := by
    have : 2 * π / 3 = π - π / 3 := by ring
    rw [this, cos_pi_sub, cos_pi_div_three]; norm_num
  have h2 : cos (4 * π / 3) = -1 / 2 := by
    have : 4 * π / 3 = π / 3 + π := by ring
    rw [this, cos_add_pi, cos_pi_div_three]; norm_num
  have s1 : sin (2 * π / 3) = sqrt 3 / 2 := by
    have : 2 * π / 3 = π - π / 3 := by ring
    rw [this, sin_pi_sub, sin_pi_div_three]
  have s2 : sin (4 * π / 3) = -(sqrt 3 / 2) := by
    have : 4 * π / 3 = π / 3 + π := by ring
    rw [this, sin_add_pi, sin_pi_div_three]
  have h3 : sqrt 3 ^ 2 = 3 := sq_sqrt (by norm_num)
  rw [sin_sub, sin_sub, h1, h2, s1, s2]
  have := sin_sq_add_cos_sq x
  nlinarith

/-- J.115 a: the stated current solves the equation of the winding. -/
theorem winding_solution (L R w A t : ℝ) (hR : 0 < R) :
    let Z2 := R ^ 2 + w ^ 2 * L ^ 2
    let i : ℝ → ℝ := fun s => w * A / Z2 * (R * sin (w * s) - w * L * cos (w * s))
    HasDerivAt i (w * A / Z2 * (R * w * cos (w * t) + w * L * w * sin (w * t))) t ∧
      L * (w * A / Z2 * (R * w * cos (w * t) + w * L * w * sin (w * t))) + R * i t
        = w * A * sin (w * t) := by
  intro Z2 i
  have hZ : 0 < Z2 := by positivity
  constructor
  · have hl : HasDerivAt (fun s : ℝ => w * s) w t := by simpa using (hasDerivAt_id t).const_mul w
    have h := ((hl.sin.const_mul R).sub (hl.cos.const_mul (w * L))).const_mul (w * A / Z2)
    convert h using 1
    ring
  · have e : L * (w * A / Z2 * (R * w * cos (w * t) + w * L * w * sin (w * t))) + R * i t
        = w * A / Z2 * (Z2 * sin (w * t)) := by
      simp only [i, Z2]
      ring
    rw [e]
    field_simp

/-- J.115 c: load, day and source for the table. -/
theorem one_day : (3 / 2 : ℝ) * 2 * (100000 / 3) = 100000 ∧ (100000 : ℝ) * 86400 = 8.64e9 ∧
    (3 / 2 : ℝ) * 0.05 * (100000 / 3) + 1500 + 100000 = 104000 ∧
    (104000 : ℝ) * 86400 = 8.9856e9 := by norm_num

/-- J.115 b: the braking factor grows while the reactance is below the resistance. -/
theorem braking_grows (R x y : ℝ) (hx : 0 ≤ x) (hxy : x < y) (hy : y ≤ R) :
    x / (R ^ 2 + x ^ 2) < y / (R ^ 2 + y ^ 2) := by
  have hR : 0 < R := by linarith
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have h : 0 < (y - x) * (R ^ 2 - x * y) := by
    apply mul_pos (by linarith)
    nlinarith
  nlinarith

end FreeEnergy
