/-
Machine-checked cores of Appendix C.25 of
"Biology, Quantum Biology and Biophysics" (Han Jae Jun).

Theorem C.68(iii) classifies the Chapter 14 singlet yield on [4/5,1] by the sign of a
quartic Q.  Everything that classification rests on is checked here:

* `yield_derivative_numerator` : the polynomial identity  N'D - N D' = 8 Q.
* `D_pos`                      : the denominator never vanishes on [4/5,1].
* `Q_strictMonoOn`             : Q is strictly increasing on [4/5,1] (uniqueness).
* `quartic_sign_change`        : Q(4/5) < 0 < Q(1)              (existence).
* `Q_unique_zero`              : hence exactly one critical point there.
* `cos_arctan_half_sq`         : Corollary C.70, cos(arctan(1/2))^2 = 4/5.
-/
import Mathlib

namespace Bio

noncomputable def N (u : ℝ) : ℝ := (u - 1) * (5*u - 4) * (2*u + 3)
noncomputable def D (u : ℝ) : ℝ := 8 * (u^2 + 4) * (9 - 4*u)
noncomputable def Q (u : ℝ) : ℝ := 78*u^4 - 472*u^3 + 1443*u^2 - 432*u - 492
noncomputable def N' (u : ℝ) : ℝ := 30*u^2 - 6*u - 19
noncomputable def D' (u : ℝ) : ℝ := -96*u^2 + 144*u - 128

/-- `N'` really is the derivative of `N`, not a polynomial asserted to be it. -/
theorem N_hasDerivAt (u : ℝ) : HasDerivAt N (N' u) u := by
  have h : HasDerivAt (fun x : ℝ => 10*x^3 - 3*x^2 - 19*x + 12)
      (10*(3*u^2) - 3*(2*u) - 19 + 0) u := by
    simpa using
      ((((hasDerivAt_pow 3 u).const_mul (10:ℝ)).sub
        ((hasDerivAt_pow 2 u).const_mul (3:ℝ))).sub
        ((hasDerivAt_id u).const_mul (19:ℝ))).add_const (12:ℝ)
  have e : N = fun x : ℝ => 10*x^3 - 3*x^2 - 19*x + 12 := by
    funext x; unfold N; ring
  rw [e]; convert h using 1; unfold N'; ring

/-- `D'` really is the derivative of `D`.  This is the step whose absence allowed a
transcription error to survive: `D` is cubic, not quadratic. -/
theorem D_hasDerivAt (u : ℝ) : HasDerivAt D (D' u) u := by
  have h : HasDerivAt (fun x : ℝ => -32*x^3 + 72*x^2 - 128*x + 288)
      (-32*(3*u^2) + 72*(2*u) - 128 + 0) u := by
    simpa using
      ((((hasDerivAt_pow 3 u).const_mul (-32:ℝ)).add
        ((hasDerivAt_pow 2 u).const_mul (72:ℝ))).sub
        ((hasDerivAt_id u).const_mul (128:ℝ))).add_const (288:ℝ)
  have e : D = fun x : ℝ => -32*x^3 + 72*x^2 - 128*x + 288 := by
    funext x; unfold D; ring
  rw [e]; convert h using 1; unfold D'; ring

/-- **Theorem C.68(iii), the identity.**  The numerator of `(N/D)'` is exactly `8Q`,
so `dp_S/du` carries exactly the sign of `Q`. -/
theorem yield_derivative_numerator (u : ℝ) :
    N' u * D u - N u * D' u = 8 * Q u := by
  unfold N N' D D' Q; ring

/-- The identity above is about the genuine derivative of `N/D`: at any `u` where the
denominator does not vanish, `(N/D)' = 8Q/D^2`.  This closes the gap between the
polynomial identity and the statement it is used for. -/
theorem yield_hasDerivAt {u : ℝ} (hu : D u ≠ 0) :
    HasDerivAt (fun x => N x / D x) (8 * Q u / (D u)^2) u := by
  have h := (N_hasDerivAt u).div (D_hasDerivAt u) hu
  convert h using 1
  rw [yield_derivative_numerator]

/-- The yield denominator is strictly positive on `[4/5,1]`. -/
theorem D_pos {u : ℝ} (h₁ : (4:ℝ)/5 ≤ u) (h₂ : u ≤ 1) : 0 < D u := by
  unfold D; nlinarith [sq_nonneg u]

/-- `N` and `D` are the chapter's numerator and denominator: at the two endpoint
readings the numerator vanishes, which is `p_S = 3/4` at both ends of the band. -/
theorem N_endpoints : N (4/5) = 0 ∧ N 1 = 0 := by
  constructor <;> · unfold N; norm_num

/-- **Uniqueness half of Theorem C.68(iii).**  `Q` is strictly increasing on `[4/5,1]`. -/
theorem Q_strictMonoOn {a b : ℝ} (ha : (4:ℝ)/5 ≤ a) (hab : a < b) (hb : b ≤ 1) :
    Q a < Q b := by
  have hb0 : (4:ℝ)/5 ≤ b := le_trans ha (le_of_lt hab)
  have ha1 : a ≤ 1 := le_of_lt (lt_of_lt_of_le hab hb)
  have key : Q b - Q a = (b - a) *
      (78*(b^3 + b^2*a + b*a^2 + a^3) - 472*(b^2 + b*a + a^2) + 1443*(b + a) - 432) := by
    unfold Q; ring
  have hpos : 0 < 78*(b^3 + b^2*a + b*a^2 + a^3) - 472*(b^2 + b*a + a^2)
      + 1443*(b + a) - 432 := by
    nlinarith [sq_nonneg (a - 1), sq_nonneg (b - 1), sq_nonneg (a - b),
               mul_nonneg (sub_nonneg.2 ha1) (sub_nonneg.2 hb),
               mul_nonneg (sub_nonneg.2 ha) (sub_nonneg.2 hb0)]
  have : 0 < Q b - Q a := by rw [key]; exact mul_pos (sub_pos.2 hab) hpos
  linarith

/-- **Existence half.**  `Q` changes sign across `[4/5,1]`. -/
theorem quartic_sign_change : Q (4/5) < 0 ∧ 0 < Q 1 := by
  constructor <;> · unfold Q; norm_num

/-- Exactly one critical point in `[4/5,1]`: two zeros of `Q` there coincide. -/
theorem Q_unique_zero {a b : ℝ}
    (ha₁ : (4:ℝ)/5 ≤ a) (ha₂ : a ≤ 1) (hb₁ : (4:ℝ)/5 ≤ b) (hb₂ : b ≤ 1)
    (hqa : Q a = 0) (hqb : Q b = 0) : a = b := by
  rcases lt_trichotomy a b with h | h | h
  · exact absurd (Q_strictMonoOn ha₁ h hb₂) (by rw [hqa, hqb]; exact lt_irrefl 0)
  · exact h
  · exact absurd (Q_strictMonoOn hb₁ h ha₂) (by rw [hqa, hqb]; exact lt_irrefl 0)

/-- **Corollary C.70.**  At the endpoint reading the second consistent inclination is
`arctan (1/2)`, whose squared cosine is exactly `4/5` -- the other pre-image of the
numerator.  So the blind pair is `{cos^2 t = 1, cos^2 t = 4/5}`. -/
theorem cos_arctan_half_sq : (Real.cos (Real.arctan (1/2)))^2 = 4/5 := by
  rw [Real.cos_arctan, div_pow, one_pow, Real.sq_sqrt (by positivity)]
  norm_num

end Bio
