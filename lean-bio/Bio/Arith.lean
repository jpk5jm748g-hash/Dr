/-
Exact arithmetic certificates of Appendix C of
"Biology, Quantum Biology and Biophysics" (Han Jae Jun).

Every statement here is an exact rational fact that the appendix prints.  They are
machine-checked so that no printed constant rests on a floating-point evaluation.

* `C11a_box_bound`     : Lemma C.11a, the row-sum bound that implies six of the floors.
* `C11a_floor_implied` : Lemma C.11a, floors for i >= 3 hold automatically.
* `C67a_margin`        : Corollary C.67a, the Chapter 46 margin and the digit it misses.
* `C58a_width`         : Theorem C.58a(i), the classically open width, exactly.
* `C58a_lift`          : Theorem C.58a(ii), the lift above the unconstrained rate.
* `C70_gap`            : Corollary C.70, the maximal |cos t| ambiguity is 1 - 2/sqrt 5.
-/
import Mathlib

namespace Bio

/-- **Lemma C.11a.**  With the exact row sum of `G` from the chapter's Section 21,
`8 * (6476038145 / 2^32) < 12.0626`. -/
theorem C11a_box_bound : (8 : ℚ) * (6476038145 / 2^32) < 120626/10000 := by norm_num

/-- **Lemma C.11a.**  Hence at `b_3 = 16` the floor `d_i >= 3` already holds with room,
and `b_i = (i+1)^2` is increasing, so the six floors with `i >= 3` are implied and only
two of the eight can bind.  The count of affine tests is `16 + 2 = 18`. -/
theorem C11a_floor_implied : (3 : ℚ) < 16 - 120626/10000 := by norm_num

theorem C11a_first_two_bind : (4 : ℚ) - 120626/10000 < 3 ∧ (9 : ℚ) - 120626/10000 < 3 := by
  constructor <;> norm_num

theorem C11a_test_count : 16 + 2 = 18 := by norm_num

/-- **Corollary C.67a.**  The Chapter 46 margin in lowest terms. -/
theorem C67a_reduce : (192978 : ℚ) / 238433000 = 96489 / 119216500 := by norm_num

/-- **Corollary C.67a.**  The eighth significant digit the chapter claims is not
reached: `0.00080935 < 96489/119216500 < 0.00080936`, certified by exact integer
comparison.  A lower bound may therefore be printed as `0.00080935`, not `0.00080936`. -/
theorem C67a_margin :
    (80935 : ℚ) / 10^8 < 96489 / 119216500 ∧ (96489 : ℚ) / 119216500 < 80936 / 10^8 := by
  constructor <;> norm_num

/-- **Theorem C.58a(i).**  The classically open width in the run-2 constrained
quaternary space at delta = 1/5, exactly in the printed digits. -/
theorem C58a_width :
    (14099711963 : ℚ)/10^10 - 9235603572/10^10 = 4864108391/10^10 := by norm_num

/-- **Theorem C.58a(ii).**  The lift above the unconstrained achievable rate. -/
theorem C58a_lift :
    (9235603572 : ℚ)/10^10 - 8837674/10^7 = 397929572/10^10 := by norm_num

/-- **Corollary C.70.**  The maximal ambiguity in `|cos t|` is `1 - 2/sqrt 5`, and its
half -- the minimax radius -- is `1/2 - 1/sqrt 5`.  Both are strictly positive. -/
theorem C70_gap :
    (0:ℝ) < 1 - 2 / Real.sqrt 5 ∧ (1 - 2 / Real.sqrt 5) / 2 = 1/2 - 1 / Real.sqrt 5 := by
  have h5 : (0:ℝ) < Real.sqrt 5 := Real.sqrt_pos.2 (by norm_num)
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h2 : (2:ℝ) < Real.sqrt 5 := by nlinarith [hsq, h5]
  constructor
  · rw [sub_pos, div_lt_one h5]; exact h2
  · ring

/-- The two inclinations of the blind pair are distinct: `4/5 < 1`. -/
theorem C70_distinct : (4:ℚ)/5 < 1 := by norm_num

/-- **Corollary C.65a.**  At the benchmark the ratio `b/(gA)` is `55/192`, and the
linearised window `b*tau/(gA)` is `11/192`; the two are different numbers and the
proof must not interchange them. -/
theorem C65a_ratio :
    (55:ℚ)/10000 / ((8/10) * (24/1000)) = 55/192
    ∧ (55:ℚ)/10000 * (1/5) / ((8/10) * (24/1000)) = 11/192 := by
  constructor <;> norm_num

/-- **Corollary C.65a.**  `x <= -log(1-x)` on `(0,1)`, so the exact positivity window is
never shorter than the linearised one.  Here in the form the appendix uses. -/
theorem C65a_exact_ge_linearised {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    x ≤ -Real.log (1 - x) := by
  have hx : (0:ℝ) < 1 - x := by linarith
  have := Real.add_one_le_exp (-x)
  have hlog : Real.log (1 - x) ≤ -x := by
    have : Real.log (1 - x) ≤ (1 - x) - 1 := Real.log_le_sub_one_of_pos hx
    linarith
  linarith

end Bio
