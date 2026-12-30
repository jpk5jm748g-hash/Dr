/- Formal proofs, seventh part: breaches that are seen only sometimes (Theorem 79.15). -/
import Mathlib

namespace NWO

/-- The two ways of writing the condition to stay. -/
theorem stay_iff (f fg N o q : ℝ) :
    (1 - q) * (fg + N) + q * o ≤ f + N ↔ q * o ≤ (f - (1 - q) * fg) + q * N := by
  constructor <;> intro h <;> linarith

/-- For prudent people the condition to stay is concave. -/
theorem prudent (φ : ℝ → ℝ) (q γ : ℝ) (h0 : 0 ≤ q) (h1 : q ≤ 1)
    (hc : ConcaveOn ℝ Set.univ φ) (hp : ConcaveOn ℝ Set.univ (fun y => φ y - φ (y + γ))) :
    ConcaveOn ℝ Set.univ (fun y => φ y - (1 - q) * φ (y + γ)) := by
  refine ⟨convex_univ, ?_⟩
  intro x _ y _ a b ha hb hab
  have A := hc.2 (Set.mem_univ x) (Set.mem_univ y) ha hb hab
  have B := hp.2 (Set.mem_univ x) (Set.mem_univ y) ha hb hab
  simp only [smul_eq_mul] at *
  have A' := mul_le_mul_of_nonneg_left A h0
  have B' := mul_le_mul_of_nonneg_left B (by linarith : (0:ℝ) ≤ 1 - q)
  linarith
end NWO

#print axioms NWO.stay_iff
#print axioms NWO.prudent
