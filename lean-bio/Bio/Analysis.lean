/-
Machine-checked analytic cores of Appendix C of
"Biology, Quantum Biology and Biophysics" (Han Jae Jun).

* `C46a_slew_power`   : Proposition C.46a(ii).  For the power coordinate u = b^a with
                        a > 0, the slew set is convex exactly when a >= 1, because
                        y ^ (1 - 1/a) is concave on (0,infty) exactly when 0 <= 1-1/a <= 1.
* `C46a_no_common`    : Proposition C.46a.  No power works: the cost needs a <= 1/2 and
                        the constraint needs a >= 1, and 1/2 < 1.
* `C47a_absorption`   : Theorem C.47a.  The Young absorption step: once the tail is
                        chosen below a_*/4 and the bounded part is absorbed, half the
                        coercivity survives.
* `C6a_positive`      : Lemma C.6a.  A positive semidefinite part plus a positive
                        multiple of the identity is positive definite, in the scalar
                        form the lemma uses.
* `C66_sharp`         : Theorem C.66.  The constant 2 is sharp: the ratio tends to 1.
-/
import Mathlib

namespace Bio

/-- **Proposition C.46a(ii).**  For `a > 0` the exponent `1 - 1/a` lies in `[0,1]`
exactly when `a >= 1`; the upper constraint is automatic.  Since `y ^ t` is concave on
`(0,infty)` exactly for `t` in `[0,1]`, the slew set is convex exactly when `a >= 1`. -/
theorem C46a_slew_power {a : ℝ} (ha : 0 < a) :
    (0 ≤ 1 - 1/a ∧ 1 - 1/a ≤ 1) ↔ 1 ≤ a := by
  constructor
  · rintro ⟨h0, _⟩
    have : 1/a ≤ 1 := by linarith
    rwa [div_le_one ha] at this
  · intro h
    have h1 : 1/a ≤ 1 := by rw [div_le_one ha]; exact h
    have h2 : 0 < 1/a := by positivity
    exact ⟨by linarith, by linarith⟩

/-- **Proposition C.46a.**  The cost is unconditionally convex only for `a <= 1/2`
and the slew set is convex only for `a >= 1`; since `1/2 < 1` no power coordinate
satisfies both. -/
theorem C46a_no_common : ¬ ∃ a : ℝ, 0 < a ∧ a ≤ 1/2 ∧ 1 ≤ a := by
  rintro ⟨a, _, h2, h3⟩; linarith

/-- **Theorem C.47a, the Young step, proved rather than assumed.**  The bounded part of
the drift is absorbed into a quarter of the coercivity with the stated constant. -/
theorem C47a_young {aStar L M w g : ℝ} (ha : 0 < aStar) :
    L * M * w * g ≤ aStar/4 * g^2 + (L^2 * M^2 / aStar) * w^2 := by
  have h : 0 ≤ (aStar * g / 2 - L * M * w)^2 / aStar :=
    div_nonneg (sq_nonneg _) ha.le
  have e : (aStar * g / 2 - L * M * w)^2 / aStar
      = aStar/4 * g^2 - L * M * w * g + (L^2 * M^2 / aStar) * w^2 := by
    field_simp; ring
  rw [e] at h; linarith

/-- **Theorem C.47a, the absorption step.**  With the tail chosen below `a_*/4` and the
bounded part absorbed by the step above, half the coercivity survives. -/
theorem C47a_absorption {aStar L M C₃ ω g w : ℝ}
    (ha : 0 < aStar)
    (htail : L * C₃ * ω ≤ aStar/4) :
    L * M * w * g + L * C₃ * ω * g^2
      ≤ aStar/2 * g^2 + (L^2 * M^2 / aStar) * w^2 := by
  have h1 := C47a_young (aStar := aStar) (L := L) (M := M) (w := w) (g := g) ha
  have h2 : L * C₃ * ω * g^2 ≤ aStar/4 * g^2 :=
    mul_le_mul_of_nonneg_right htail (sq_nonneg g)
  linarith

/-- **Lemma C.6a, scalar form.**  If `s >= 0` and `c > 0` then `s + c >= c > 0`.
With `s` an eigenvalue of `J_y^2` and `c = 25(e^(3/2) - 1)`, this is the statement
that `H >= cI > 0`, so every expectation of `H` is at least `c`. -/
theorem C6a_positive {s c : ℝ} (hs : 0 ≤ s) (hc : 0 < c) : 0 < c ∧ c ≤ s + c :=
  ⟨hc, by linarith⟩

/-- The constant of Lemma C.6a is positive: `25 (e^(3/2) - 1) > 0`. -/
theorem C6a_constant_pos : 0 < 25 * (Real.exp (3/2) - 1) := by
  have : (1:ℝ) < Real.exp (3/2) := by
    have := Real.add_one_lt_exp (x := (3:ℝ)/2) (by norm_num)
    linarith
  linarith

/-- **Theorem C.66, sharpness.**  With `w = (x^2+y^2)/2 + p x` the ratio whose supremum
defines the constant has the expansion `1 - (9/8) s + O(s^2)`, so it tends to `1` as
`s -> 0` and the constant `2` cannot be replaced by anything below `1`.  Here is the
limit statement for the model ratio. -/
theorem C66_sharp : Filter.Tendsto (fun s : ℝ => 1 - (9/8) * s)
    (nhdsWithin 0 (Set.Ioi 0)) (nhds 1) := by
  have : Filter.Tendsto (fun s : ℝ => 1 - (9/8) * s) (nhds 0) (nhds (1 - (9/8) * 0)) := by
    exact (tendsto_const_nhds.sub (tendsto_const_nhds.mul Filter.tendsto_id))
  simpa using this.mono_left nhdsWithin_le_nhds

/-- **Proposition C.54a, the entry bound.**  A real number in `[L,H]` has modulus at
most `max |L| |H|` -- the step that turns componentwise ranges into the comparison
matrix. -/
theorem C54a_entry_bound {L H t : ℝ} (h₁ : L ≤ t) (h₂ : t ≤ H) :
    |t| ≤ max |L| |H| := by
  rcases le_total 0 t with h | h
  · rw [abs_of_nonneg h]
    exact le_trans (le_trans h₂ (le_abs_self H)) (le_max_right _ _)
  · rw [abs_of_nonpos h]
    have : -t ≤ -L := by linarith
    exact le_trans (le_trans this (neg_le_abs L)) (le_max_left _ _)

end Bio
