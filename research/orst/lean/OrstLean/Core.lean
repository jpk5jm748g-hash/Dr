import Mathlib

/-! Lean 4 / Mathlib verification of selected algebraic cores of ORST. -/

namespace ORST

/-- Theorem 2.2 (exact-two root closure): the orbit of `e` under an involution `N`
consists of `e` and `N e` only. -/
theorem root_closure {X : Type*} (N : X → X) (hN : ∀ x, N (N x) = x) (e : X) :
    ∀ k : ℕ, N^[k] e = e ∨ N^[k] e = N e := by
  intro k
  induction k with
  | zero => left; rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with h | h
    · right; rw [h]
    · left; rw [h, hN]

/-- Corollary 1.4: a distinction (two different meanings) forces at least two elements. -/
theorem non_singleton {E : Type*} [Fintype E] (a b : E) (h : a ≠ b) : 2 ≤ Fintype.card E := by
  have : Fintype.card E ≠ 0 := Fintype.card_ne_zero
  by_contra hc
  push_neg at hc
  have h1 : Fintype.card E ≤ 1 := by omega
  exact h (Fintype.card_le_one_iff.mp h1 a b)

/-- Theorem 39.1: sin^2 of the Flamm fold angle equals r_s/r. -/
theorem flamm_angle (r rs : ℝ) (hrs : 0 < rs) (h : rs < r) :
    (rs / (r - rs)) / (1 + rs / (r - rs)) = rs / r := by
  have h1 : r - rs ≠ 0 := by linarith
  have h2 : r ≠ 0 := by linarith
  field_simp
  ring

/-- Corollary 40.2 (ii): for a radial flow, θ² − σ:σ = (2/r²) d(r u²)/dr. -/
theorem radial_flow_law (u u' r : ℝ) (hr : r ≠ 0) :
    (u' + 2 * u / r) ^ 2 - (u' ^ 2 + 2 * u ^ 2 / r ^ 2) = 2 / r ^ 2 * (u ^ 2 + 2 * r * u * u') := by
  field_simp
  ring

/-- Corollary 40.2 (i): for u = H x, θ = 3H and σ = H δ, so θ² − σ:σ = 6H². -/
theorem friedmann_flow (H : ℝ) : (3 * H) ^ 2 - 3 * H ^ 2 = 6 * H ^ 2 := by ring

/-- Theorem 38.1: momentum delivered to the box in one round trip of the light. -/
theorem light_box (ε c v1 v2 : ℝ) (hc : c ≠ 0) :
    2 * ε / c * ((1 - v1 / c) - (1 - 2 * v1 / c + v2 / c)) = 2 * ε / c ^ 2 * (v1 - v2) := by
  field_simp
  ring

/-- Theorem 40.4: (p + m u)²/2m − m u²/2 = p²/2m + p u (commuting symbols). -/
theorem schrodinger_flow (p m u : ℝ) (hm : m ≠ 0) :
    (p + m * u) ^ 2 / (2 * m) - m * u ^ 2 / 2 = p ^ 2 / (2 * m) + p * u := by
  field_simp
  ring

/-- Corollary 40.5 (ii): H² + Ḣ = ä/a for H = ȧ/a. -/
theorem cosmic_potential (a ad add : ℝ) (ha : a ≠ 0) :
    (ad / a) ^ 2 + (add / a - (ad / a) ^ 2) = add / a := by ring

/-- Theorem 39.3: hypercharge is traceless on the 5, and the SU(5) anomaly of 5̄ ⊕ 10 cancels. -/
theorem su5_hypercharge : 3 * (-(1 : ℚ) / 3) + 2 * (1 / 2) = 0 := by norm_num
theorem su5_anomaly : (-1 : ℤ) + (5 - 4) = 0 := by norm_num

/-- Corollary 41.3: Hamiltonian constraint with Λ, from G_nn + Λ g_nn = κ T_nn with g_nn = −1. -/
theorem hamiltonian_lambda (A G ρ Λ c : ℝ) (hc : c ≠ 0)
    (h : A / (2 * c ^ 2) - Λ = 8 * Real.pi * G * ρ / c ^ 2) :
    A = 16 * Real.pi * G * ρ + 2 * Λ * c ^ 2 := by
  have hc2 : c ^ 2 ≠ 0 := pow_ne_zero 2 hc
  have e1 : A / (2 * c ^ 2) = 8 * Real.pi * G * ρ / c ^ 2 + Λ := by linarith
  have e2 : A = 2 * c ^ 2 * (A / (2 * c ^ 2)) := by field_simp
  rw [e2, e1]
  field_simp
  ring

/-- Corollary 2.2 (Chapter 10.14): 3.17272³ < 32, hence 2^(5/3) > 3.17272. -/
theorem cube_bound : (317272 / 100000 : ℚ) ^ 3 < 32 := by norm_num

end ORST
