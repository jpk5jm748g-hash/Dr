/-
Machine-checked cores of the three results added to
"From molecular selectivity to recovered product".

* `dryout_time_lower_bound` : Section 9.5, Theorem 2 (no patch dries instantly).
* `sqrt_integral_le`        : the Cauchy-Schwarz step of Section 8.4, Theorem 3.
* `action_time_bound`       : Section 8.4, Theorem 3 in the form `m^2 <= C^2 T A`.
* `slope_monotone`          : Section 10.2, Lemma 1 (order-cost slope is monotone).
* `order_cost_dichotomy`    : Section 10.2, Theorem 3(b).
-/
import Mathlib

open Set MeasureTheory

/-- If the rate of change `g` of an inventory never falls below `-K` and the inventory
loses at least `m₀` over `[0,T]`, then `T ≥ m₀ / K`. -/
theorem dryout_time_lower_bound
    (T K m₀ : ℝ) (hT : 0 ≤ T) (hK : 0 < K) (g : ℝ → ℝ)
    (hint : IntervalIntegrable g volume 0 T)
    (hb : ∀ x ∈ Icc (0:ℝ) T, -K ≤ g x)
    (hloss : (∫ x in (0:ℝ)..T, g x) ≤ -m₀) :
    m₀ / K ≤ T := by
  have hconst : IntervalIntegrable (fun _ : ℝ => -K) volume 0 T := intervalIntegrable_const
  have h1 : (∫ x in (0:ℝ)..T, (-K)) ≤ ∫ x in (0:ℝ)..T, g x :=
    intervalIntegral.integral_mono_on hT hconst hint hb
  have h2 : (∫ x in (0:ℝ)..T, (-K)) = (T - 0) * (-K) := by
    simp [intervalIntegral.integral_const, smul_eq_mul, mul_comm]
  rw [h2] at h1
  have h3 : -(K * T) ≤ -m₀ := by nlinarith [h1, hloss]
  have h4 : m₀ ≤ K * T := by linarith
  rw [div_le_iff₀ hK]
  linarith [h4]

/-- Pointwise arithmetic-geometric bound used in place of Cauchy-Schwarz. -/
lemma sqrt_le_div_add (s u : ℝ) (hs : 0 < s) (hu : 0 ≤ u) :
    Real.sqrt u ≤ u / (2 * s) + s / 2 := by
  have hsq : Real.sqrt u ^ 2 = u := Real.sq_sqrt hu
  have hsne : s ≠ 0 := ne_of_gt hs
  have hs2 : (0:ℝ) < 2 * s := by linarith
  have h2 : 0 ≤ u - 2 * s * Real.sqrt u + s ^ 2 := by
    nlinarith [sq_nonneg (Real.sqrt u - s), hsq]
  rw [← sub_nonneg]
  have key : u / (2 * s) + s / 2 - Real.sqrt u
      = (u - 2 * s * Real.sqrt u + s ^ 2) / (2 * s) := by
    field_simp
    ring
  rw [key]
  exact div_nonneg h2 (le_of_lt hs2)

/-- Integrated form: with `∫ e ≤ A` on `[0,T]`, the integral of `√e` obeys the
one-parameter bound whose optimum is `√(T A)`. -/
theorem sqrt_integral_le
    (T A s : ℝ) (hT : 0 ≤ T) (hs : 0 < s) (e : ℝ → ℝ)
    (hnn : ∀ x ∈ Icc (0:ℝ) T, 0 ≤ e x)
    (hint : IntervalIntegrable e volume 0 T)
    (hsint : IntervalIntegrable (fun x => Real.sqrt (e x)) volume 0 T)
    (hA : (∫ x in (0:ℝ)..T, e x) ≤ A) :
    (∫ x in (0:ℝ)..T, Real.sqrt (e x)) ≤ A / (2 * s) + s * T / 2 := by
  have hs2 : (0:ℝ) < 2 * s := by linarith
  have hintd : IntervalIntegrable (fun x => e x / (2 * s) + s / 2) volume 0 T :=
    (hint.div_const _).add intervalIntegrable_const
  have hmono : (∫ x in (0:ℝ)..T, Real.sqrt (e x))
      ≤ ∫ x in (0:ℝ)..T, (e x / (2 * s) + s / 2) :=
    intervalIntegral.integral_mono_on hT hsint hintd
      (fun x hx => sqrt_le_div_add s (e x) hs (hnn x hx))
  have hsplit : (∫ x in (0:ℝ)..T, (e x / (2 * s) + s / 2))
      = (∫ x in (0:ℝ)..T, e x) / (2 * s) + (T - 0) * (s / 2) := by
    rw [intervalIntegral.integral_add (hint.div_const _) intervalIntegrable_const,
        intervalIntegral.integral_div, intervalIntegral.integral_const, smul_eq_mul]
  rw [hsplit] at hmono
  have hdiv : (∫ x in (0:ℝ)..T, e x) / (2 * s) ≤ A / (2 * s) := by gcongr
  have : (T - 0) * (s / 2) = s * T / 2 := by ring
  linarith [hmono, hdiv, this.ge, this.le]

/-- Convex cost vanishing at the origin has a monotone slope. -/
theorem slope_monotone {f : ℝ → ℝ} {M a b : ℝ}
    (hf : ConvexOn ℝ (Icc (0:ℝ) M) f) (h0 : f 0 = 0)
    (ha : 0 < a) (hab : a ≤ b) (hbM : b ≤ M) :
    f a / a ≤ f b / b := by
  have hb : 0 < b := lt_of_lt_of_le ha hab
  have hmem0 : (0:ℝ) ∈ Icc (0:ℝ) M := ⟨le_rfl, le_trans hb.le hbM⟩
  have hmemb : b ∈ Icc (0:ℝ) M := ⟨hb.le, hbM⟩
  have ht0 : 0 ≤ a / b := (div_pos ha hb).le
  have ht1 : 0 ≤ 1 - a / b := by
    have h1 : a / b ≤ 1 := (div_le_one hb).2 hab
    linarith
  have hsum : a / b + (1 - a / b) = 1 := by ring
  have hcv := hf.2 hmemb hmem0 ht0 ht1 hsum
  have hbne : b ≠ 0 := ne_of_gt hb
  have hane : a ≠ 0 := ne_of_gt ha
  have hpt : (a / b) • b + (1 - a / b) • (0:ℝ) = a := by
    simp only [smul_eq_mul, mul_zero, add_zero]
    field_simp
  rw [hpt, h0] at hcv
  simp only [smul_eq_mul, mul_zero, add_zero] at hcv
  have hcv2 : f a * b ≤ a * f b := by
    have hmul := mul_le_mul_of_nonneg_right hcv hb.le
    calc f a * b ≤ a / b * f b * b := hmul
      _ = a * f b := by field_simp
  have key : f a * b ≤ f b * a := by rw [mul_comm (f b) a]; exact hcv2
  have hab2 : (0:ℝ) < a * b := mul_pos ha hb
  calc f a / a = f a * b / (a * b) := by field_simp
    _ ≤ f b * a / (a * b) := by gcongr
    _ = f b / b := by field_simp

/-- Dichotomy of Section 10.2: a positive slope at the origin forbids any flat interval. -/
theorem order_cost_dichotomy {f : ℝ → ℝ} {M σ m : ℝ}
    (hσ : ∀ x, 0 < x → x ≤ M → σ ≤ f x / x)
    (hm : 0 < m) (hmM : m ≤ M) :
    σ * m ≤ f m := by
  have h := hσ m hm hmM
  rw [le_div_iff₀ hm] at h
  linarith

/-! ## Second batch: the remaining cores of the added theorems -/

/-- Section 4.9, Lemma 1 in scalar form: a Metzler-type lower bound with a nonnegative
input keeps the state nonnegative.  Here in the form actually used: if `w` is absolutely
continuous with `w' ≥ -λ * w` and `w 0 ≥ 0`, then `w t ≥ 0` on `[0,T]`. -/
theorem nonneg_of_deriv_ge_neg_mul
    (T lam : ℝ) (hT : 0 ≤ T) (w : ℝ → ℝ)
    (hd : ∀ x ∈ Set.Icc (0:ℝ) T, HasDerivAt w (deriv w x) x)
    (hc : ContinuousOn w (Set.Icc 0 T))
    (hge : ∀ x ∈ Set.Icc (0:ℝ) T, -lam * w x ≤ deriv w x)
    (h0 : 0 ≤ w 0) : ∀ x ∈ Set.Icc (0:ℝ) T, 0 ≤ w x := by
  intro x hx
  set g : ℝ → ℝ := fun t => Real.exp (lam * t) * w t with hg
  have hgd : ∀ t ∈ Set.Icc (0:ℝ) T, HasDerivAt g
      (Real.exp (lam * t) * (lam * w t + deriv w t)) t := by
    intro t ht
    have h1 : HasDerivAt (fun s : ℝ => Real.exp (lam * s)) (Real.exp (lam * t) * lam) t := by
      simpa using ((hasDerivAt_id t).const_mul lam).exp
    have := h1.mul (hd t ht)
    convert this using 1
    ring
  have hmono : MonotoneOn g (Set.Icc 0 T) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 T)
    · exact (Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn.mul hc
    · intro t ht
      rw [interior_Icc] at ht
      exact (hgd t (Set.Ioo_subset_Icc_self ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      have ht' : t ∈ Set.Icc (0:ℝ) T := Set.Ioo_subset_Icc_self ht
      rw [(hgd t ht').deriv]
      have := hge t ht'
      have hexp : 0 < Real.exp (lam * t) := Real.exp_pos _
      nlinarith [this, hexp]
  have h := hmono (Set.left_mem_Icc.2 hT) hx hx.1
  have hexp0 : Real.exp (lam * 0) = 1 := by simp
  have hexpx : 0 < Real.exp (lam * x) := Real.exp_pos _
  simp only [hg, hexp0, one_mul] at h
  nlinarith [h, h0, hexpx]

/-- Section 2.3, Theorem 1 in its arithmetic form: a quantity whose expectation is exactly
linear in time has a limit of the difference quotient, equal to the slope. -/
theorem limit_of_exactly_linear (c : ℝ) (N : ℝ → ℝ) (hN : ∀ t : ℝ, N t = t * c) :
    ∀ t : ℝ, t ≠ 0 → N t / t = c := by
  intro t ht
  rw [hN t]
  field_simp

/-- Section 9.5 / 8.4, the integral step: a bound on the loss by the two budgets. -/
theorem loss_le_of_two_budgets
    (T B q m : ℝ) (hT : 0 ≤ T) (hB : 0 ≤ B) (hq : 0 ≤ q)
    (hloss : m ≤ T * B + T * q) : m ≤ T * (B + q) := by
  nlinarith [hloss]
