import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.39(i): with weights that sum to one, the mean square difference of the two prices is at least
what the two separate margins give. -/
theorem margins_suffice {ι : Type*} [Fintype ι] (w m c : ι → ℝ) (a b s t : ℝ)
    (hw : ∀ i, 0 ≤ w i) (h1 : ∑ i, w i = 1) (ha : ∑ i, w i * m i = a) (hb : ∑ i, w i * c i = b)
    (hs0 : 0 < s) (ht0 : 0 < t)
    (hs : ∑ i, w i * (m i - a) ^ 2 = s ^ 2) (ht : ∑ i, w i * (c i - b) ^ 2 = t ^ 2) :
    (a - b) ^ 2 + (s - t) ^ 2 ≤ ∑ i, w i * (m i - c i) ^ 2 := by
  have z1 : ∑ i, w i * (m i - a) = 0 := by
    have : ∑ i, w i * (m i - a) = ∑ i, w i * m i - (∑ i, w i) * a := by
      rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    rw [this, ha, h1]; ring
  have z2 : ∑ i, w i * (c i - b) = 0 := by
    have : ∑ i, w i * (c i - b) = ∑ i, w i * c i - (∑ i, w i) * b := by
      rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    rw [this, hb, h1]; ring
  have q : 0 ≤ ∑ i, w i * (t * (m i - a) - s * (c i - b)) ^ 2 :=
    Finset.sum_nonneg (fun i _ => mul_nonneg (hw i) (sq_nonneg _))
  have e1 : ∑ i, w i * (t * (m i - a) - s * (c i - b)) ^ 2
      = t ^ 2 * ∑ i, w i * (m i - a) ^ 2 + s ^ 2 * ∑ i, w i * (c i - b) ^ 2
        - 2 * s * t * ∑ i, w i * ((m i - a) * (c i - b)) := by
    rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  have e2 : ∑ i, w i * (m i - c i) ^ 2
      = ∑ i, w i * (m i - a) ^ 2 + ∑ i, w i * (c i - b) ^ 2 + (a - b) ^ 2 * ∑ i, w i
        + 2 * (a - b) * ∑ i, w i * (m i - a) - 2 * (a - b) * ∑ i, w i * (c i - b)
        - 2 * ∑ i, w i * ((m i - a) * (c i - b)) := by
    simp only [Finset.mul_sum]
    rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib,
      ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [e1, hs, ht] at q
  have hst : 0 < s * t := mul_pos hs0 ht0
  have cov : ∑ i, w i * ((m i - a) * (c i - b)) ≤ s * t := by
    by_contra h
    push_neg at h
    have := mul_lt_mul_of_pos_left h hst
    nlinarith
  rw [e2, hs, ht, h1, z1, z2]
  nlinarith

/-- Theorem 79.40: splitting and joining records changes nothing that anybody else receives,
and whoever keeps her part of the old use and the old payment has her old bill. -/
theorem record_travels {ι κ : Type*} [Fintype ι] [Fintype κ] (p b : κ → ℝ) (B : ℝ)
    (bi : ι → κ → ℝ) (Bi : ι → ℝ) (x : ι → κ → ℝ)
    (hb : ∀ k, ∑ i, bi i k = b k) (hB : ∑ i, Bi i = B) :
    (∑ i, (Bi i + ∑ k, p k * (x i k - bi i k)) = B + ∑ k, p k * ((∑ i, x i k) - b k)) ∧
    ∀ i, Bi i + ∑ k, p k * (bi i k - bi i k) = Bi i := by
  constructor
  · rw [Finset.sum_add_distrib, hB, Finset.sum_comm]
    congr 1
    refine Finset.sum_congr rfl (fun k _ => ?_)
    rw [← Finset.mul_sum, Finset.sum_sub_distrib, hb]
  · intro i; simp

/-- Theorem 79.41(ii): one fixed payment for all, no household and no supplier below the old tariff,
only if the old fixed parts differ by no more than the gain. -/
theorem one_fee {ι : Type*} (φ g : ι → ℝ) :
    (∃ F, ∀ i, φ i ≤ F ∧ F ≤ φ i + g i) → ∀ i j, φ i - φ j ≤ g j := by
  rintro ⟨F, h⟩ i j
  linarith [(h i).1, (h j).2]

/-- Theorem 79.39(iv), one unit of old use: the advantage of the price of the hour over the mean price,
apart from a term that adds up to zero, does not contain what the household pays. -/
theorem hour_advantage {ι : Type*} [Fintype ι] (w m c : ι → ℝ) (b β : ℝ)
    (h : ∑ i, w i * (c i - b) = 0) :
    ∑ i, w i * (β / 2 * (m i - c i) ^ 2)
      - ∑ i, w i * ((m i - c i) * (β * (m i - b)) - β / 2 * (m i - b) ^ 2)
      = β / 2 * ∑ i, w i * (c i - b) ^ 2 := by
  rw [← Finset.sum_sub_distrib, Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by ring)
end NWO

#print axioms NWO.margins_suffice
#print axioms NWO.record_travels
#print axioms NWO.one_fee
#print axioms NWO.hour_advantage
