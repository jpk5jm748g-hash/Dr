/-
Machine-checked cores of Appendix C of
"Biology, Quantum Biology and Biophysics" (Han Jae Jun).

* `C45a_witness`      : Remark C.45a.  A 2x2 Metzler, constant-preserving matrix that
                        is NOT w-conservative and has lambda_max(S) = (sqrt 2 - 1)/2 > 0,
                        so constant preservation alone does not force the vanishing of
                        Theorem C.45.
* `C54a_gershgorin2`  : Proposition C.54a in the 2x2 case: the symmetrised comparison
                        matrix bounds the Euclidean one-sided Lipschitz constant.
-/
import Mathlib

namespace Bio

/-- The witness matrix of Remark C.45a and its symmetric part. -/
noncomputable def Mw : Matrix (Fin 2) (Fin 2) ℝ := !![-1, 1; 0, 0]
noncomputable def Sw : Matrix (Fin 2) (Fin 2) ℝ := !![-1, 1/2; 1/2, 0]

/-- `Mw` is Metzler: its off-diagonal entries are nonnegative. -/
theorem Mw_metzler : 0 ≤ Mw 0 1 ∧ 0 ≤ Mw 1 0 := by
  unfold Mw; constructor <;> norm_num

/-- `Mw` is constant-preserving: every row sums to zero. -/
theorem Mw_rowsums : Mw 0 0 + Mw 0 1 = 0 ∧ Mw 1 0 + Mw 1 1 = 0 := by
  unfold Mw; constructor <;> norm_num

/-- `Mw` is NOT w-conservative with `w = (1,1)`: the column sums do not vanish. -/
theorem Mw_not_conservative : Mw 0 0 + Mw 1 0 ≠ 0 := by
  unfold Mw; norm_num

/-- `Sw` is the symmetric part of `Mw`. -/
theorem Sw_is_sym_part :
    Sw 0 0 = (Mw 0 0 + Mw 0 0)/2 ∧ Sw 0 1 = (Mw 0 1 + Mw 1 0)/2 ∧
    Sw 1 0 = (Mw 1 0 + Mw 0 1)/2 ∧ Sw 1 1 = (Mw 1 1 + Mw 1 1)/2 := by
  unfold Mw Sw; refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

/-- **Remark C.45a.**  `(sqrt 2 - 1)/2` is a root of the characteristic polynomial
`l^2 + l - 1/4` of `Sw`, and it is strictly positive.  So dropping w-conservation
leaves `lambda_max(S) > 0`: both hypotheses of Theorem C.45 are needed. -/
theorem C45a_witness :
    (((Real.sqrt 2 - 1)/2)^2 + ((Real.sqrt 2 - 1)/2) - 1/4 = 0)
    ∧ 0 < (Real.sqrt 2 - 1)/2 := by
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h1 : (1:ℝ) < Real.sqrt 2 := by
    have : Real.sqrt 1 < Real.sqrt 2 := Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    simpa using this
  constructor
  · field_simp; nlinarith [h2]
  · linarith

/-- The characteristic polynomial of `Sw` really is `l^2 + l - 1/4`: its trace is
`-1` and its determinant is `-1/4`. -/
theorem Sw_trace_det :
    Sw 0 0 + Sw 1 1 = -1 ∧ Sw 0 0 * Sw 1 1 - Sw 0 1 * Sw 1 0 = -1/4 := by
  unfold Sw; constructor <;> norm_num

/-- **Proposition C.54a, 2x2 case.**  If a symmetric `S` is dominated entrywise by a
comparison matrix `C` -- on the diagonal by value, off it in modulus -- then every
Rayleigh quotient of `S` is at most the largest row sum of `C`.  This is the Gershgorin
step the proposition uses, proved by an explicit sum of squares, with no appeal to an
eigenvalue library. -/
theorem C54a_gershgorin2
    (s00 s01 s11 c00 c01 c11 x y : ℝ)
    (h00 : s00 ≤ c00) (h11 : s11 ≤ c11)
    (habs : |s01| ≤ c01)
    (hx : x^2 + y^2 = 1) :
    s00 * x^2 + 2 * s01 * x * y + s11 * y^2 ≤ max (c00 + c01) (c11 + c01) := by
  obtain ⟨hlo, hhi⟩ := abs_le.1 habs
  -- the off-diagonal term, by the identity
  --   c01 (x^2+y^2) - 2 s01 x y = (c01+s01)(x-y)^2/2 + (c01-s01)(x+y)^2/2
  have hcross : 2 * s01 * x * y ≤ c01 * (x^2 + y^2) := by
    nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ c01 + s01) (sq_nonneg (x - y)),
               mul_nonneg (by linarith : (0:ℝ) ≤ c01 - s01) (sq_nonneg (x + y))]
  -- the diagonal terms, against the largest row sum
  have hc0 : c00 ≤ max (c00 + c01) (c11 + c01) - c01 := by
    have := le_max_left (c00 + c01) (c11 + c01); linarith
  have hc1 : c11 ≤ max (c00 + c01) (c11 + c01) - c01 := by
    have := le_max_right (c00 + c01) (c11 + c01); linarith
  have hdiag : s00 * x^2 + s11 * y^2
      ≤ (max (c00 + c01) (c11 + c01) - c01) * (x^2 + y^2) := by
    nlinarith [sq_nonneg x, sq_nonneg y]
  rw [hx] at hcross hdiag
  linarith

/-- **Proposition C.54a, the entry bound in the form the proof uses.**  A real number in
`[L,H]` has modulus at most `max |L| |H|`. -/
theorem C54a_entry_bound_witness {L H t : ℝ} (h₁ : L ≤ t) (h₂ : t ≤ H) :
    |t| ≤ max |L| |H| := by
  rcases le_total 0 t with h | h
  · rw [abs_of_nonneg h]
    exact le_trans (le_trans h₂ (le_abs_self H)) (le_max_right _ _)
  · rw [abs_of_nonpos h]
    exact le_trans (le_trans (by linarith : -t ≤ -L) (neg_le_abs L)) (le_max_left _ _)

end Bio
