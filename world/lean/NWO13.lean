import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.35: one price at which total use is unchanged. x old use, y new use, v worths. -/
theorem same_total {ι : Type*} [Fintype ι] (v : ι → ℝ → ℝ) (x y : ι → ℝ) (p : ℝ)
    (hy : ∀ i z, v i z - p * z ≤ v i (y i) - p * y i) (hs : ∑ i, y i = ∑ i, x i) :
    (∀ i, v i (x i) ≤ v i (y i) - p * (y i - x i)) ∧ (∑ i, p * (y i - x i) = 0) ∧
    (∀ z : ι → ℝ, ∑ i, z i = ∑ i, x i → ∑ i, v i (z i) ≤ ∑ i, v i (y i)) := by
  refine ⟨fun i => ?_, ?_, fun z hz => ?_⟩
  · have := hy i (x i); linarith
  · rw [← Finset.mul_sum, Finset.sum_sub_distrib, hs, sub_self, mul_zero]
  · have h : ∑ i, (v i (z i) - p * z i) ≤ ∑ i, (v i (y i) - p * y i) :=
      Finset.sum_le_sum (fun i _ => hy i (z i))
    rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hz, hs] at h
    linarith

/-- Theorem 79.36: one step of the price from a to b; xa, xb the choices, x0 the recorded use. -/
theorem one_step (v : ℝ → ℝ) (a b xa xb x0 : ℝ)
    (ha : ∀ z, v z - a * (z - x0) ≤ v xa - a * (xa - x0))
    (hb : ∀ z, v z - b * (z - x0) ≤ v xb - b * (xb - x0)) :
    (a - b) * (xa - x0) ≤ (v xb - b * (xb - x0)) - (v xa - a * (xa - x0)) ∧
    (v xb - b * (xb - x0)) - (v xa - a * (xa - x0)) ≤ (a - b) * (xb - x0) := by
  have h1 := ha xb
  have h2 := hb xa
  constructor <;> nlinarith
end NWO

#print axioms NWO.same_total
#print axioms NWO.one_step
