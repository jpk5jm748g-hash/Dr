import Mathlib
namespace NWO

/-- Theorem 79.33(i): the demand of trust if only the part w of the gain can be withdrawn. -/
theorem withdrawable (δ γ q h t p w : ℝ) (hd : δ < 1) (hq : 0 < q) :
    γ ≤ q * (h + t + p + δ / (1 - δ) * (w + t)) ↔
      -((1 - δ) * (h - γ / q + p) + δ * w) ≤ t := by
  have h1 : 0 < 1 - δ := by linarith
  have e : h + t + p + δ / (1 - δ) * (w + t) - γ / q
      = (t + ((1 - δ) * (h - γ / q + p) + δ * w)) / (1 - δ) := by
    field_simp
    ring
  constructor
  · intro H
    have H2 : γ / q ≤ h + t + p + δ / (1 - δ) * (w + t) := by
      rw [div_le_iff₀ hq]; linarith
    have H3 : 0 ≤ (t + ((1 - δ) * (h - γ / q + p) + δ * w)) / (1 - δ) := by
      rw [← e]; linarith
    have H4 := mul_nonneg H3 h1.le
    rw [div_mul_cancel₀ _ h1.ne'] at H4
    linarith
  · intro H
    have H3 : 0 ≤ (t + ((1 - δ) * (h - γ / q + p) + δ * w)) / (1 - δ) :=
      div_nonneg (by linarith) h1.le
    rw [← e] at H3
    have H2 : γ / q ≤ h + t + p + δ / (1 - δ) * (w + t) := by linarith
    rw [div_le_iff₀ hq] at H2
    linarith

/-- Theorem 79.33(ii): what a voluntary promise can bring. -/
theorem voluntary (δ b x w p : ℝ) (hd : δ < 1) :
    0 ≤ (b - x) / (1 - δ) + δ * w / (1 - δ) + p ↔ x ≤ b + δ * w + (1 - δ) * p := by
  have h1 : 0 < 1 - δ := by linarith
  have e : (b - x) / (1 - δ) + δ * w / (1 - δ) + p
      = (b + δ * w + (1 - δ) * p - x) / (1 - δ) := by
    field_simp
    ring
  rw [e, le_div_iff₀ h1]
  constructor <;> intro h <;> linarith
end NWO

#print axioms NWO.withdrawable
#print axioms NWO.voluntary
