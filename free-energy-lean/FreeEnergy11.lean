import Mathlib
open Real
namespace FreeEnergy

/-- J.139 (a): the slider leaves its rest. -/
theorem launch_moves (K I Ic m t : ℝ) (hK : 0 < K) (hI : Ic < I) (hm : 0 < m) (ht : 0 < t) :
    0 < K * (I - Ic) / (2 * m) * t ^ 2 := by
  have : 0 < I - Ic := by linarith
  positivity

/-- J.139 (b): the lower bound of the release is positive for every nonzero change. -/
theorem release_positive (D g : ℝ) (hg : g ≠ 0) : 0 < 1 / 2 * (√(D ^ 2 + 4 * g ^ 2) - D) := by
  have hp : 0 < g ^ 2 := by positivity
  have : D < √(D ^ 2 + 4 * g ^ 2) := by
    calc D ≤ |D| := le_abs_self D
      _ = √(D ^ 2) := (Real.sqrt_sq_eq_abs D).symm
      _ < √(D ^ 2 + 4 * g ^ 2) := Real.sqrt_lt_sqrt (sq_nonneg D) (by linarith)
  linarith

/-- J.139 (c): a detuning that changes sign on the stroke has a zero there. -/
theorem stroke_crosses (f : ℝ → ℝ) (a : ℝ) (ha : 0 ≤ a) (hf : ContinuousOn f (Set.Icc 0 a))
    (h0 : f 0 ≤ 0) (h1 : 0 ≤ f a) : ∃ s ∈ Set.Icc 0 a, f s = 0 :=
  intermediate_value_Icc ha hf ⟨h0, h1⟩

/-- J.139 (c): around the zero the stiffness lies below every positive bound. -/
theorem stroke_opens (f : ℝ → ℝ) (Z b s0 : ℝ) (hf : Continuous f) (hb : 0 < b) (h0 : f s0 = 0) :
    ∃ d > 0, ∀ s, |s - s0| < d → Z * f s ^ 2 < b := by
  have hc : Continuous fun s => Z * f s ^ 2 := by fun_prop
  have := (Metric.continuous_iff.mp hc) s0 b hb
  obtain ⟨d, hd, h⟩ := this
  refine ⟨d, hd, fun s hs => ?_⟩
  have h2 := h s (by rwa [Real.dist_eq])
  rw [Real.dist_eq, h0] at h2
  have := (abs_lt.mp h2).2
  linarith

end FreeEnergy
