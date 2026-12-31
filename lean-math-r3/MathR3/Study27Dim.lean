import Mathlib
/-! Study 27, pass 91: the similarity dimension is bounded by the logarithm of the
number of maps, through the inequality `1 ≤ N * rmax ^ s`. -/
namespace MathR3.Study27Dim

theorem one_le_card_mul_pow {ι : Type*} (s : Finset ι) (r : ι → ℝ) (rmax e : ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hle : ∀ i ∈ s, r i ≤ rmax) (hrm : 0 ≤ rmax)
    (he : 0 ≤ e) (hsum : ∑ i ∈ s, r i ^ e = 1) :
    (1 : ℝ) ≤ s.card * rmax ^ e := by
  have hb : ∀ i ∈ s, r i ^ e ≤ rmax ^ e := fun i hi =>
    Real.rpow_le_rpow (hr i hi) (hle i hi) he |>.trans_eq rfl
  calc (1 : ℝ) = ∑ i ∈ s, r i ^ e := hsum.symm
    _ ≤ ∑ _i ∈ s, rmax ^ e := Finset.sum_le_sum hb
    _ = s.card * rmax ^ e := by rw [Finset.sum_const, nsmul_eq_mul]

end MathR3.Study27Dim
