import Mathlib
open Real
namespace FreeEnergy

/-- J.128 (a): Schur form of the modulus under a fixed source. -/
theorem modulus_hill (K n B mu : ℝ) (hm : 0 < mu) :
    (K + n ^ 2 * (B ^ 2 / (2 * mu))) - (-(n * B / mu)) ^ 2 / (1 / mu)
      = K - n ^ 2 * (B ^ 2 / (2 * mu)) := by
  field_simp; ring

/-- J.128 (a): the elimination of the field as a completed square. -/
theorem modulus_square (K n B mu p b : ℝ) (hm : 0 < mu) :
    1 / 2 * (K + n ^ 2 * B ^ 2 / (2 * mu)) * p ^ 2 - n * B / mu * p * b + b ^ 2 / (2 * mu)
      = 1 / 2 * (K - n ^ 2 * B ^ 2 / (2 * mu)) * p ^ 2 + (b - n * B * p) ^ 2 / (2 * mu) := by
  field_simp; ring

/-- J.128 (b): the share of the ball and the sign of the curvature. -/
theorem ball_share (K G w N : ℝ) (hN : 0 < N) (h : K + G < 1 / 3 * w) :
    1 / 2 * (K + G) * N + (1 / 2 - 2 / 3) * w * N < 0 := by
  nlinarith

/-- J.129 (b): the greatest lowering lies at half the line width. -/
theorem resonance_max (d k : ℝ) (hk : 0 < k) : d / (d ^ 2 + k ^ 2 / 4) ≤ 1 / k := by
  rw [div_le_div_iff₀ (by positivity) hk]
  nlinarith [sq_nonneg (d - k / 2)]

/-- J.129 (b): equality at half the line width. -/
theorem resonance_value (k : ℝ) (hk : 0 < k) : (k / 2) / ((k / 2) ^ 2 + k ^ 2 / 4) = 1 / k := by
  field_simp; ring

/-- J.131 (b): the quality factor that the birefringence asks for. -/
theorem quality_needed (K w Q : ℝ) (hK : 0 < K) (hw : 0 < w) :
    K < 1 / 2 * w * Q ↔ 2 / (w / K) < Q := by
  rw [div_div_eq_mul_div, div_lt_iff₀ hw]
  constructor <;> intro h <;> linarith

/-- J.131 (a): value of the Lagrangian after the modulus has followed the field. -/
theorem modulus_follows (K n s : ℝ) (hK : K ≠ 0) :
    -(1 / 2 * K * (-(n * s) / K) ^ 2) + 0 - n * (-(n * s) / K) * s * (-1) * (-1) - 0
      = 1 / 2 * (n ^ 2 * s ^ 2 / K) := by
  field_simp; ring

/-- J.130 (a): only the reservoir remains when field and magnet return. -/
theorem reservoir_only (r0 r1 f0 f1 m0 m1 g loss W : ℝ)
    (h : r0 + f0 + m0 = r1 + f1 + m1 + g + loss + W) (hf : f0 = f1) (hm : m0 = m1) :
    W = r0 - r1 - g - loss := by linarith

end FreeEnergy
