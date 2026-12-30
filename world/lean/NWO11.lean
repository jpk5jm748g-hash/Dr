import Mathlib
open Finset

namespace NWO

/-- Theorem 79.28(i), last step: whoever stands in the middle, weights on circles bound the cost from below. -/
theorem cover_bound {P C : Type*} [Fintype P] [Fintype C] (m : P → C → ℝ) (hm : ∀ i c, 0 ≤ m i c)
    (z : P → ℝ) (R y : C → ℝ) (hz : ∀ i, 0 ≤ z i) (hy : ∀ c, 0 ≤ y c)
    (hc : ∀ c, R c ≤ ∑ i, m i c * z i) (hi : ∀ i, ∑ c, m i c * y c ≤ 1) :
    ∑ c, y c * R c ≤ ∑ i, z i := by
  calc ∑ c, y c * R c ≤ ∑ c, y c * ∑ i, m i c * z i :=
        sum_le_sum fun c _ => mul_le_mul_of_nonneg_left (hc c) (hy c)
    _ = ∑ i, z i * ∑ c, m i c * y c := by
        simp only [mul_sum]
        rw [sum_comm]
        exact sum_congr rfl fun i _ => sum_congr rfl fun c _ => by ring
    _ ≤ ∑ i, z i * 1 := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hi i) (hz i)
    _ = ∑ i, z i := by simp

/-- Theorem 79.29, the adding up: `a k` is the squared distance to a point, `d k` how much more
that point gives the loudest group than the payments of round `k`. -/
theorem loudest (a d : ℕ → ℝ) (η n : ℝ) (hη : 0 < η) (ha : ∀ k, 0 ≤ a k)
    (h : ∀ k, a (k + 1) ≤ a k - 2 * η * d k + η ^ 2 * n) (K : ℕ) :
    ∑ k ∈ range K, d k ≤ a 0 / (2 * η) + K * (η * n / 2) := by
  have key : ∀ K : ℕ, 2 * η * ∑ k ∈ range K, d k ≤ a 0 - a K + K * (η ^ 2 * n) := by
    intro K
    induction K with
    | zero => simp
    | succ K ih =>
      rw [sum_range_succ, mul_add]
      push_cast
      have := h K
      linarith
  have h1 := key K
  have h2 := ha K
  have h3 : a 0 / (2 * η) + K * (η * n / 2) = (a 0 + K * (η ^ 2 * n)) / (2 * η) := by
    field_simp
  rw [h3, le_div_iff₀ (by positivity)]
  linarith

/-- Theorem 79.30: fear is a greater temptation, and the faith that is needed. -/
theorem fear (π ℓ γ r : ℝ) (hπ : 0 < π) (hℓ : 0 ≤ ℓ) :
    ((1 - π) * ℓ ≤ π * (r - γ) ↔ γ + (1 - π) / π * ℓ ≤ r) ∧
    (γ < r → ((1 - π) * ℓ ≤ π * (r - γ) ↔ ℓ / (ℓ + (r - γ)) ≤ π)) := by
  constructor
  · have e : γ + (1 - π) / π * ℓ = γ + ((1 - π) * ℓ) / π := by ring
    rw [e, ← le_sub_iff_add_le', div_le_iff₀ hπ, mul_comm (r - γ) π]
  · intro hr
    have hp : 0 < ℓ + (r - γ) := by linarith
    rw [div_le_iff₀ hp]
    constructor <;> intro h <;> nlinarith
end NWO

#print axioms NWO.cover_bound
#print axioms NWO.loudest
#print axioms NWO.fear
