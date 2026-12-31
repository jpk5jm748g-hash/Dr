/-
Free Energy: Magnetic Engine and Power Sources (Jaejun Han)
Machine-checked core of the proofs, third part: protected transfer, ready cells, occupation spectrum.
-/
import Mathlib

open Filter Topology MeasureTheory ProbabilityTheory
open scoped ComplexConjugate ENNReal

namespace FreeEnergy

/-! ## 13. Protected transfer (Chapters 28 to 31) -/

section dark
variable {A : Type*} [Ring A] [Algebra ℂ A] [StarRing A] [StarModule ℂ A]

/-- A jump operator `L = λP + QKQ` with `PQ = QP = 0` acts on the protected sector as a number. -/
theorem jump_on_protected (P Q K r : A) (l : ℂ) (hQP : Q * P = 0)
    (hr : P * r = r) : (l • P + Q * K * Q) * r = l • r := by
  have h : Q * r = 0 := by rw [← hr, ← mul_assoc, hQP, zero_mul]
  rw [add_mul, smul_mul_assoc, hr, mul_assoc, h, mul_zero, add_zero]

/-- The dissipator vanishes on the protected sector: the transfer has no loss there. -/
theorem dissipator_dark (P Q K r : A) (l : ℂ) (hQP : Q * P = 0)
    (hPQ : P * Q = 0) (hPs : star P = P) (hQs : star Q = Q) (hr : P * r = r) (hr' : r * P = r) :
    (l • P + Q * K * Q) * r * star (l • P + Q * K * Q)
      - (1 / 2 : ℂ) • (star (l • P + Q * K * Q) * (l • P + Q * K * Q) * r
        + r * (star (l • P + Q * K * Q) * (l • P + Q * K * Q))) = 0 := by
  set L := l • P + Q * K * Q with hL
  have hLs : star L = (conj l) • P + Q * star K * Q := by
    rw [hL, star_add, star_smul, hPs, star_mul, star_mul, hQs, mul_assoc]; rfl
  have h1 : L * r = l • r := jump_on_protected P Q K r l hQP hr
  have h2 : star L * r = (conj l) • r := by
    rw [hLs]; exact jump_on_protected P Q (star K) r (conj l) hQP hr
  have hQ : r * Q = 0 := by rw [← hr', mul_assoc, hPQ, mul_zero]
  have h3 : r * star L = (conj l) • r := by
    rw [hLs, mul_add, mul_smul_comm, hr', ← mul_assoc, ← mul_assoc, hQ, zero_mul, zero_mul, add_zero]
  have h4 : r * L = l • r := by
    rw [hL, mul_add, mul_smul_comm, hr', ← mul_assoc, ← mul_assoc, hQ, zero_mul, zero_mul, add_zero]
  rw [h1, smul_mul_assoc, h3, mul_assoc, h1, mul_smul_comm, h2, ← mul_assoc, h3, smul_mul_assoc, h4]
  simp only [smul_smul]
  rw [mul_comm (conj l) l, ← two_smul ℂ, smul_smul, smul_smul]
  norm_num

end dark

/-- The exchange of the two-state system is unitary. -/
theorem exchange_unitary (th : ℝ) :
    let U : Matrix (Fin 2) (Fin 2) ℂ :=
      !![(Real.cos th : ℂ), -Complex.I * Real.sin th; -Complex.I * Real.sin th, (Real.cos th : ℂ)]
    U * U.conjTranspose = 1 := by
  intro U
  have h := Complex.sin_sq_add_cos_sq (th : ℂ)
  have hc : conj (Complex.cos (th : ℂ)) = Complex.cos th := by
    rw [← Complex.cos_conj, Complex.conj_ofReal]
  have hs : conj (Complex.sin (th : ℂ)) = Complex.sin th := by
    rw [← Complex.sin_conj, Complex.conj_ofReal]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [U, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply, hc, hs] <;>
    first
      | (linear_combination h - Complex.sin (th : ℂ) ^ 2 * Complex.I_sq)
      | ring

/-- Full compression at zero stiffness (Chapters 11 and 115): determinant `-|b|²`, so one direction is negative. -/
theorem zero_stiffness_det (a : ℝ) (b : ℂ) :
    (!![(a : ℂ), b; conj b, 0]).det = -((Complex.normSq b : ℝ) : ℂ) := by
  rw [Matrix.det_fin_two_of, mul_zero, zero_sub, Complex.mul_conj]

/-! ## 14. Ready cells (Theorems XXI.12 and J.63 a) -/

/-- Independent cells that are ready with a probability of at least `p > 0`:
    with probability one infinitely many of them are ready. -/
theorem infinitely_many_ready {W : Type*} [MeasurableSpace W] (mu : Measure W) [IsProbabilityMeasure mu]
    (R : ℕ → Set W) (hm : ∀ n, MeasurableSet (R n)) (hi : iIndepSet R mu) (p : ℝ≥0∞) (hp : p ≠ 0)
    (h : ∀ n, p ≤ mu (R n)) : mu (limsup R atTop) = 1 := by
  apply measure_limsup_eq_one hm hi
  have h1 : ∑' _ : ℕ, p = ∞ := ENNReal.tsum_const_eq_top_of_ne_zero hp
  exact top_unique (h1 ▸ ENNReal.tsum_le_tsum h)

/-! ## 15. Occupation spectrum (Chapter 115) -/

/-- The vector with the weights `(6/π²)/n²` is normalized. -/
theorem occupation_normalized : HasSum (fun n : ℕ => 6 / Real.pi ^ 2 * (1 / (n : ℝ) ^ 2)) 1 := by
  have h := hasSum_zeta_two.mul_left (6 / Real.pi ^ 2)
  have hp : Real.pi ≠ 0 := Real.pi_ne_zero
  convert h using 1
  field_simp

/-- Its mean occupation number is infinite. -/
theorem occupation_energy_diverges :
    ¬ Summable (fun n : ℕ => (n : ℝ) * (6 / Real.pi ^ 2 * (1 / (n : ℝ) ^ 2))) := by
  intro h
  have hp : Real.pi ≠ 0 := Real.pi_ne_zero
  have h1 := h.mul_left (Real.pi ^ 2 / 6)
  apply Real.not_summable_one_div_natCast
  convert h1 using 1
  ext n
  rcases Nat.eq_zero_or_pos n with h0 | h0
  · simp [h0]
  · have : (n : ℝ) ≠ 0 := by exact_mod_cast h0.ne'
    field_simp

/-! ## 16. Quantum release for finite systems (Theorems J.30, J.64, J.98) -/

/-- The mean energy of a normalized state is at least the lowest energy.
    With a trial state this gives the lower bound of the release. -/
theorem release_lower_bound {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (H : E →L[ℂ] E) (e0 raw : ℝ) (hH : ∀ x : E, e0 * ‖x‖ ^ 2 ≤ (inner ℂ x (H x)).re)
    (x : E) (hx : ‖x‖ = 1) : raw - (inner ℂ x (H x)).re ≤ raw - e0 := by
  have := hH x
  rw [hx] at this
  linarith

/-- No motion of the slider gives more work than the fall to the lowest energy (J.90). -/
theorem work_bound (Kin0 Kin1 H0 H1 WL Emin : ℝ) (h : WL + Kin1 = Kin0 + H0 - H1)
    (hK : 0 ≤ Kin1) (hE : Emin ≤ H1) : WL ≤ Kin0 + H0 - Emin := by linarith

end FreeEnergy
