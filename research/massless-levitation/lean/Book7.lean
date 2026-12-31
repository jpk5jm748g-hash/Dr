import Mathlib

namespace MassBook
open Matrix

/-- Theorem 35.135 (ii): matrix element of the flux on the ring times the flux of the winding is m Bohr magnetons times the field. -/
theorem t35_135_ring (e h me a m B : ℝ) (hme : me ≠ 0) (ha : a ≠ 0) :
    (e*h*m/(2*Real.pi*me*a^2))*(Real.pi*a^2*B) = m*(e*h/(2*me))*B := by
  have := Real.pi_ne_zero
  field_simp; ring

/-- Theorem 35.135 (i): the pulse area of the spin. -/
theorem t35_135_time (g mu B h : ℝ) (hg : g ≠ 0) (hm : mu ≠ 0) (hB : B ≠ 0) (hh : h ≠ 0) :
    (g*mu*B/(2*h))*(Real.pi*h/(g*mu*B)) = Real.pi/2 := by
  field_simp; ring

/-- Theorem 35.136 (i): the energy of atoms commutes with every drive of the branch. -/
theorem t35_136_comm {n m : Type*} [Fintype n] [DecidableEq n] [Fintype m] [DecidableEq m]
    (H : Matrix n n ℂ) (S : Matrix m m ℂ) :
    (kroneckerMap (·*·) H (1 : Matrix m m ℂ)) * (kroneckerMap (·*·) (1 : Matrix n n ℂ) S)
      = (kroneckerMap (·*·) (1 : Matrix n n ℂ) S) * (kroneckerMap (·*·) H (1 : Matrix m m ℂ)) := by
  rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]; simp

/-- Theorem 35.136 (iii): a unitary of the branch leaves every observable of the atoms unchanged. -/
theorem t35_136_atoms {n m : Type*} [Fintype n] [DecidableEq n] [Fintype m] [DecidableEq m]
    (A : Matrix n n ℂ) (U : Matrix m m ℂ) (h : Uᴴ * U = 1) :
    (kroneckerMap (·*·) (1 : Matrix n n ℂ) Uᴴ) * (kroneckerMap (·*·) A (1 : Matrix m m ℂ))
      * (kroneckerMap (·*·) (1 : Matrix n n ℂ) U) = kroneckerMap (·*·) A (1 : Matrix m m ℂ) := by
  rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]; simp [h]

/-- Theorem 35.136 (ii): what is left in a subspace that the ideal state avoids is at most the distance. -/
theorem t35_136_error {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] (P : E →L[ℂ] E)
    (hP : ‖P‖ ≤ 1) (x y : E) (d : ℝ) (hy : P y = 0) (hd : ‖x - y‖ ≤ d) : ‖P x‖^2 ≤ d^2 := by
  have h1 : P x = P (x - y) := by rw [map_sub, hy, sub_zero]
  have h2 : ‖P x‖ ≤ d := by
    rw [h1]
    calc ‖P (x-y)‖ ≤ ‖P‖*‖x-y‖ := P.le_opNorm _
      _ ≤ 1*‖x-y‖ := mul_le_mul_of_nonneg_right hP (norm_nonneg _)
      _ ≤ d := by rw [one_mul]; exact hd
  exact pow_le_pow_left₀ (norm_nonneg _) h2 2

/-- Corollary 35.134 (ii): the drive has the mean zero during the pulse. -/
theorem t35_134 (t : ℝ) : 2*((-Complex.I)*(Real.cos t : ℂ)*(Real.sin t : ℂ)).re = 0 := by
  simp [Complex.mul_re, Complex.mul_im, -Complex.ofReal_cos, -Complex.ofReal_sin]

end MassBook
