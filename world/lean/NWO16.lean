import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.42(i): prices h instead of the costs c lose exactly half of beta times the mean square error. -/
theorem wrong_cost {ι : Type*} [Fintype ι] (w m c h : ι → ℝ) (β : ℝ) :
    ∑ i, w i * (β / 2 * (m i - c i) ^ 2)
      - ∑ i, w i * ((m i - c i) * (β * (m i - h i)) - β / 2 * (m i - h i) ^ 2)
      = β / 2 * ∑ i, w i * (h i - c i) ^ 2 := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by ring)

/-- Theorem 79.42(ii): a posted difference helps exactly if it is less than twice the true one. -/
theorem twice (d e : ℝ) (he : 0 < e) : 0 < d ^ 2 - (e - d) ^ 2 ↔ e < 2 * d := by
  constructor
  · intro h
    have h2 : 0 < e * (2 * d - e) := by nlinarith
    have := pos_of_mul_pos_of_pos_left h2 he.le
    linarith
  · intro h
    have := mul_pos he (sub_pos.mpr h)
    nlinarith

/-- Theorem 79.43(ii): with the old tariff open and an offer that is not below the old margins, no household and
no supplier has less, and together they have the whole gain of those who accept. -/
theorem offer_safe (φ g F : ℝ) (hF : φ ≤ F) (hg : F ≤ φ + g) :
    0 ≤ φ + g - F ∧ 0 ≤ F - φ ∧ (φ + g - F) + (F - φ) = g :=
  ⟨by linarith, by linarith, by ring⟩

/-- Theorem 79.43(iii): all gains can be reached with nobody below the old tariff and the supplier whole
exactly if the offers M, the least of old margin plus gain in each class, cover the old margins. -/
theorem everyone_iff {ι κ : Type*} [Fintype ι] (cl : ι → κ) (φ g : ι → ℝ) (M : κ → ℝ)
    (hM : ∀ i, M (cl i) ≤ φ i + g i) (hr : ∀ i, ∃ j, cl j = cl i ∧ M (cl i) = φ j + g j) :
    (∃ F : κ → ℝ, (∀ i, F (cl i) ≤ φ i + g i) ∧ ∑ i, φ i ≤ ∑ i, F (cl i))
      ↔ ∑ i, φ i ≤ ∑ i, M (cl i) := by
  constructor
  · rintro ⟨F, h1, h2⟩
    refine h2.trans (Finset.sum_le_sum (fun i _ => ?_))
    obtain ⟨j, hj, e⟩ := hr i
    rw [e, ← hj]
    exact h1 j
  · intro h
    exact ⟨M, hM, h⟩
end NWO

#print axioms NWO.wrong_cost
#print axioms NWO.twice
#print axioms NWO.offer_safe
#print axioms NWO.everyone_iff
