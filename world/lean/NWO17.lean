import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.40(v): with one price for each class of hours the mean square error splits into the part inside the
classes, which no such list can change, and the distance to the class means. So the class means are best. -/
theorem class_means {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ] (w c : ι → ℝ) (a : ι → κ)
    (μ h : κ → ℝ) (hμ : ∀ k, ∑ i ∈ univ.filter (fun i => a i = k), w i * (c i - μ k) = 0) :
    ∑ i, w i * (h (a i) - c i) ^ 2
      = ∑ i, w i * (μ (a i) - c i) ^ 2 + ∑ i, w i * (h (a i) - μ (a i)) ^ 2 := by
  have cross : ∑ i, w i * (c i - μ (a i)) * (h (a i) - μ (a i)) = 0 := by
    rw [← Finset.sum_fiberwise univ a]
    refine Finset.sum_eq_zero (fun k _ => ?_)
    have : ∑ i ∈ univ.filter (fun i => a i = k), w i * (c i - μ (a i)) * (h (a i) - μ (a i))
        = (∑ i ∈ univ.filter (fun i => a i = k), w i * (c i - μ k)) * (h k - μ k) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl (fun i hi => ?_)
      rw [(Finset.mem_filter.mp hi).2]
    rw [this, hμ k, zero_mul]
  have e : ∑ i, w i * (h (a i) - c i) ^ 2
      = ∑ i, w i * (μ (a i) - c i) ^ 2 + ∑ i, w i * (h (a i) - μ (a i)) ^ 2
        - 2 * ∑ i, w i * (c i - μ (a i)) * (h (a i) - μ (a i)) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [e, cross]; ring

theorem class_means_best {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ] (w c : ι → ℝ) (a : ι → κ)
    (μ h : κ → ℝ) (hw : ∀ i, 0 ≤ w i)
    (hμ : ∀ k, ∑ i ∈ univ.filter (fun i => a i = k), w i * (c i - μ k) = 0) :
    ∑ i, w i * (μ (a i) - c i) ^ 2 ≤ ∑ i, w i * (h (a i) - c i) ^ 2 := by
  rw [class_means w c a μ h hμ]
  have := Finset.sum_nonneg (fun i (_ : i ∈ univ) => mul_nonneg (hw i) (sq_nonneg (h (a i) - μ (a i))))
  linarith

/-- Theorem 79.39(iii): if the share of each group in an hour is within the fraction δ of its share overall, the mean
price of the hour is within δ times the spread of the overall mean. -/
theorem hour_mean_close {ι : Type*} [Fintype ι] (ρ r m : ι → ℝ) (M δ : ℝ) (hρ : ∀ i, 0 ≤ ρ i)
    (h1 : ∑ i, ρ i = 1) (h2 : ∑ i, r i = 1) (hM : ∑ i, ρ i * m i = M) (hd : 0 ≤ δ)
    (hr : ∀ i, |r i - ρ i| ≤ δ * ρ i) :
    (∑ i, r i * m i - M) ^ 2 ≤ δ ^ 2 * ∑ i, ρ i * (m i - M) ^ 2 := by
  have e : ∑ i, r i * m i - M = ∑ i, (r i - ρ i) * (m i - M) := by
    have : ∑ i, (r i - ρ i) * (m i - M)
        = ∑ i, r i * m i - ∑ i, ρ i * m i - (∑ i, r i) * M + (∑ i, ρ i) * M := by
      rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
        ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl (fun i _ => by ring)
    rw [this, h1, h2, hM]; ring
  have b : |∑ i, r i * m i - M| ≤ δ * ∑ i, ρ i * |m i - M| := by
    rw [e, Finset.mul_sum]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum (fun i _ => ?_))
    rw [abs_mul]
    have := mul_le_mul_of_nonneg_right (hr i) (abs_nonneg (m i - M))
    linarith
  have cs : (∑ i, ρ i * |m i - M|) ^ 2 ≤ ∑ i, ρ i * (m i - M) ^ 2 := by
    obtain ⟨A, hA⟩ : ∃ A, A = ∑ i, ρ i * |m i - M| := ⟨_, rfl⟩
    have n : 0 ≤ ∑ i, ρ i * (|m i - M| - A) ^ 2 :=
      Finset.sum_nonneg (fun i _ => mul_nonneg (hρ i) (sq_nonneg _))
    have y : ∀ i, ρ i * (|m i - M| - A) ^ 2
        = ρ i * (m i - M) ^ 2 - 2 * A * (ρ i * |m i - M|) + A ^ 2 * ρ i := by
      intro i
      have := sq_abs (m i - M)
      linear_combination (ρ i) * this
    rw [Finset.sum_congr rfl (fun i _ => y i), Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, ← hA, h1] at n
    rw [← hA]
    nlinarith
  have s0 : 0 ≤ ∑ i, ρ i * |m i - M| := Finset.sum_nonneg (fun i _ => mul_nonneg (hρ i) (abs_nonneg _))
  calc (∑ i, r i * m i - M) ^ 2 = |∑ i, r i * m i - M| ^ 2 := (sq_abs _).symm
    _ ≤ (δ * ∑ i, ρ i * |m i - M|) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) b 2
    _ = δ ^ 2 * (∑ i, ρ i * |m i - M|) ^ 2 := by ring
    _ ≤ δ ^ 2 * ∑ i, ρ i * (m i - M) ^ 2 := mul_le_mul_of_nonneg_left cs (sq_nonneg δ)
end NWO

#print axioms NWO.class_means
#print axioms NWO.class_means_best
#print axioms NWO.hour_mean_close
