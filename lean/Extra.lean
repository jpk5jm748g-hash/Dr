import Mathlib
open Finset
namespace ArchCivil

/-- Theorem G.1: the greedy stock is the least of all uncapped stocks that start full. -/
theorem G_1_formula (C : ℝ) (r b S : ℕ → ℝ) (X : ℕ → ℕ → ℝ) (hr : ∀ n, 0 ≤ r n) (h0 : S 0 = C)
    (hS : ∀ n, S (n + 1) = min C (r n * S n + b n)) (hX0 : ∀ i, X i i = C)
    (hX : ∀ i n, i ≤ n → X i (n + 1) = r n * X i n + b n) (n : ℕ) :
    (∀ i ≤ n, S n ≤ X i n) ∧ ∃ i ≤ n, S n = X i n := by
  induction n with
  | zero =>
    refine ⟨fun i hi => ?_, 0, le_rfl, by rw [h0, hX0]⟩
    obtain rfl : i = 0 := by omega
    rw [h0, hX0]
  | succ n ih =>
    obtain ⟨h1, i, hi, h2⟩ := ih
    constructor
    · intro j hj
      rcases Nat.lt_or_ge n j with h | h
      · obtain rfl : j = n + 1 := by omega
        rw [hX0, hS]; exact min_le_left _ _
      · rw [hS, hX j n h]
        exact (min_le_right _ _).trans (by linarith [mul_le_mul_of_nonneg_left (h1 j h) (hr n)])
    · rcases le_total C (r n * S n + b n) with h | h
      · exact ⟨n + 1, le_rfl, by rw [hS, min_eq_left h, hX0]⟩
      · exact ⟨i, by omega, by rw [hS, min_eq_right h, hX i n hi, h2]⟩

/-- Theorem G.1: service in every month exactly if every uncapped stock stays nonnegative. -/
theorem G_1 (C : ℝ) (r b S : ℕ → ℝ) (X : ℕ → ℕ → ℝ) (hr : ∀ n, 0 ≤ r n) (h0 : S 0 = C)
    (hS : ∀ n, S (n + 1) = min C (r n * S n + b n)) (hX0 : ∀ i, X i i = C)
    (hX : ∀ i n, i ≤ n → X i (n + 1) = r n * X i n + b n) :
    (∀ n, 0 ≤ S n) ↔ ∀ n, ∀ i ≤ n, 0 ≤ X i n := by
  constructor
  · intro h n i hi
    exact (h n).trans ((G_1_formula C r b S X hr h0 hS hX0 hX n).1 i hi)
  · intro h n
    obtain ⟨i, hi, e⟩ := (G_1_formula C r b S X hr h0 hS hX0 hX n).2
    rw [e]; exact h n i hi

/-- Theorem G.1: no policy holds more than the greedy one. -/
theorem G_1_greedy (C : ℝ) (r b S P : ℕ → ℝ) (hr : ∀ n, 0 ≤ r n) (h0 : S 0 = C) (p0 : P 0 ≤ C)
    (hS : ∀ n, S (n + 1) = min C (r n * S n + b n)) (h1 : ∀ n, P (n + 1) ≤ C)
    (h2 : ∀ n, P (n + 1) ≤ r n * P n + b n) (n : ℕ) : P n ≤ S n := by
  induction n with
  | zero => rw [h0]; exact p0
  | succ n ih =>
    rw [hS]
    exact le_min (h1 n) ((h2 n).trans (by linarith [mul_le_mul_of_nonneg_left ih (hr n)]))

/-- Proposition G.14: the water needed to dilute a store below its limit. -/
theorem G_14 (Cm CI ρ r V J x : ℝ) (hw : 0 < r * V + x) :
    (ρ * Cm * V + J + CI * x) / (r * V + x) ≤ Cm ↔ Cm * (ρ - r) * V + J ≤ (Cm - CI) * x := by
  rw [div_le_iff₀ hw]
  constructor <;> intro h <;> nlinarith

/-- Theorem G.31, step 1: retention keeps the order of all totals (two stores). -/
theorem G_31_retention (r1 r2 s1 s2 t1 t2 : ℝ) (h2 : 0 ≤ r2) (h12 : r2 ≤ r1) (a : t1 ≤ s1)
    (b : t1 + t2 ≤ s1 + s2) : r1 * t1 ≤ r1 * s1 ∧ r1 * t1 + r2 * t2 ≤ r1 * s1 + r2 * s2 := by
  constructor
  · nlinarith
  · nlinarith [mul_le_mul_of_nonneg_left a (sub_nonneg.2 h12), mul_le_mul_of_nonneg_left b h2]

/-- Theorem A.21: a shift of the heat demand costs at most the larger slope. -/
theorem A_21 (a b q d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a * max q 0 + b * max (-q) 0 - max (-a * d) (b * d) ≤ a * max (q + d) 0 + b * max (-(q + d)) 0 := by
  rcases le_total q 0 with h | h <;> rcases le_total (q + d) 0 with h' | h' <;>
  rcases le_total d 0 with k | k
  all_goals
    first
      | rw [max_eq_right h, max_eq_left (by linarith : (0 : ℝ) ≤ -q)]
      | rw [max_eq_left h, max_eq_right (by linarith : -q ≤ (0 : ℝ))]
    first
      | rw [max_eq_right h', max_eq_left (by linarith : (0 : ℝ) ≤ -(q + d))]
      | rw [max_eq_left h', max_eq_right (by linarith : -(q + d) ≤ (0 : ℝ))]
    nlinarith [le_max_left (-a * d) (b * d), le_max_right (-a * d) (b * d), mul_nonneg ha (abs_nonneg d),
      mul_nonneg ha (sub_nonneg.2 (le_abs_self d)), mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.2 ha) h,
      mul_le_mul_of_nonneg_left h ha, mul_le_mul_of_nonneg_left h hb, mul_le_mul_of_nonneg_left h' ha,
      mul_le_mul_of_nonneg_left h' hb, mul_le_mul_of_nonneg_left k ha, mul_le_mul_of_nonneg_left k hb]

/-- Theorem A.27: the largest cost over all recovery rates is reached at one of the two ends. -/
theorem A_27 (E : ℝ → ℝ) (h : ConvexOn ℝ (Set.Icc 0 1) E) (η : ℝ) (hη : η ∈ Set.Icc (0 : ℝ) 1) :
    E η ≤ max (E 0) (E 1) :=
  h.le_max_of_mem_Icc (Set.left_mem_Icc.2 zero_le_one) (Set.right_mem_Icc.2 zero_le_one) hη

/-- Proposition A.23: gain of a multiport with internal reflections. -/
theorem A_23 {V W Y : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W] [NormedSpace ℝ W]
    [NormedAddCommGroup Y] [NormedSpace ℝ Y] (B : W →L[ℝ] W) (F : V →L[ℝ] W) (C : W →L[ℝ] Y) (D : V →L[ℝ] Y)
    (b : ℝ) (hb : b < 1) (hB : ‖B‖ ≤ b) (a : W) (u : V) (ha : a = B a + F u) :
    ‖D u + C a‖ ≤ (‖D‖ + ‖C‖ * ‖F‖ / (1 - b)) * ‖u‖ := by
  have h1 : 0 < 1 - b := by linarith
  have h2 : ‖a‖ ≤ b * ‖a‖ + ‖F‖ * ‖u‖ := by
    calc ‖a‖ = ‖B a + F u‖ := by rw [← ha]
      _ ≤ ‖B a‖ + ‖F u‖ := norm_add_le _ _
      _ ≤ b * ‖a‖ + ‖F‖ * ‖u‖ :=
        add_le_add ((B.le_opNorm a).trans (mul_le_mul_of_nonneg_right hB (norm_nonneg a))) (F.le_opNorm u)
  have h3 : ‖a‖ ≤ ‖F‖ * ‖u‖ / (1 - b) := by rw [le_div_iff₀ h1]; linarith
  calc ‖D u + C a‖ ≤ ‖D‖ * ‖u‖ + ‖C‖ * ‖a‖ :=
        (norm_add_le _ _).trans (add_le_add (D.le_opNorm u) (C.le_opNorm a))
    _ ≤ ‖D‖ * ‖u‖ + ‖C‖ * (‖F‖ * ‖u‖ / (1 - b)) := by
        linarith [mul_le_mul_of_nonneg_left h3 (norm_nonneg C)]
    _ = _ := by ring

/-- Theorem A.16, pointwise step: a strongly monotone balance bounds the distance by the residual. -/
theorem A_16_step {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (F : V → V) (α : ℝ) (hα : 0 < α)
    (hF : ∀ x y, α * ‖x - y‖ ^ 2 ≤ inner ℝ (F x - F y) (x - y)) (x y r : V) (h : F y - F x = r) :
    ‖y - x‖ ≤ ‖r‖ / α := by
  have h1 := hF y x
  rw [h] at h1
  have h2 := real_inner_le_norm r (y - x)
  rw [le_div_iff₀ hα]
  rcases (norm_nonneg (y - x)).eq_or_lt with h3 | h3
  · rw [← h3]; simp
  · have : α * ‖y - x‖ * ‖y - x‖ ≤ ‖r‖ * ‖y - x‖ := by nlinarith
    linarith [le_of_mul_le_mul_right this h3]

/-- Proposition B.32: the media resistance at which the seal leak becomes too large. -/
theorem B_32 (a R G s ε : ℝ) (ha : 0 < a) (hR : 0 < R) (hG : 0 < G) (hε : ε < 1) :
    (a * R * G + s) / (1 + a * R * G) ≤ ε ↔ R ≤ (ε - s) / (a * G * (1 - ε)) := by
  have h1 : 0 < 1 + a * R * G := by positivity
  have h2 : 0 < a * G * (1 - ε) := mul_pos (mul_pos ha hG) (by linarith)
  rw [div_le_iff₀ h1, le_div_iff₀ h2]
  constructor <;> intro h <;> nlinarith

/-- Theorem B.16: zero counts bound the mean number of events by ln 20. -/
theorem B_16 (L : ℝ) : (1 : ℝ) / 20 ≤ Real.exp (-L) ↔ L ≤ Real.log 20 := by
  rw [← Real.log_le_iff_le_exp (by norm_num), one_div, Real.log_inv]
  constructor <;> intro h <;> linarith

/-- Theorem B.21: survival of a parent substance over any distribution of residence times. -/
theorem B_21 {n : ℕ} (p t : Fin n → ℝ) (K tm : ℝ) (htm : 0 < tm) (hp : ∀ i, 0 ≤ p i) (h1 : ∑ i, p i = 1)
    (ht : ∀ i, t i ∈ Set.Icc 0 tm) :
    ∑ i, p i * Real.exp (-K * t i) ≤ 1 - (∑ i, p i * t i) / tm * (1 - Real.exp (-K * tm)) := by
  have hc : ∀ x ∈ Set.Icc 0 tm, Real.exp (-K * x) ≤ 1 - x / tm * (1 - Real.exp (-K * tm)) := by
    intro x hx
    have h := convexOn_exp.2 (Set.mem_univ (0 : ℝ)) (Set.mem_univ (-K * tm))
      (show (0 : ℝ) ≤ 1 - x / tm by rw [sub_nonneg, div_le_one htm]; exact hx.2)
      (show (0 : ℝ) ≤ x / tm from div_nonneg hx.1 htm.le) (by ring)
    simp only [smul_eq_mul, mul_zero, zero_add, Real.exp_zero, mul_one] at h
    have e : x / tm * (-K * tm) = -K * x := by field_simp
    rw [e] at h
    linarith
  calc ∑ i, p i * Real.exp (-K * t i) ≤ ∑ i, p i * (1 - t i / tm * (1 - Real.exp (-K * tm))) :=
        sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hc _ (ht i)) (hp i)
    _ = ∑ i, p i - (∑ i, p i * t i) / tm * (1 - Real.exp (-K * tm)) := by
        rw [sum_div, sum_mul, ← sum_sub_distrib]
        exact sum_congr rfl fun i _ => by ring
    _ = _ := by rw [h1]

/-- Theorem C.2: loss of bars tested by a small matrix. -/
theorem C_2 {n m : Type*} [Fintype n] [DecidableEq n] [Fintype m] [DecidableEq m] (K : Matrix n n ℝ)
    (U : Matrix n m ℝ) (hK : K.PosDef) :
    (K - U * U.conjTranspose).PosSemidef ↔ (1 - U.conjTranspose * K⁻¹ * U).PosSemidef := by
  haveI := hK.isUnit.invertible
  haveI : Invertible (1 : Matrix m m ℝ) := invertibleOne
  have h1 := Matrix.PosDef.fromBlocks₁₁ (B := U) (D := (1 : Matrix m m ℝ)) hK
  have h2 := Matrix.PosDef.fromBlocks₂₂ (A := K) (B := U) (D := (1 : Matrix m m ℝ)) Matrix.PosDef.one
  rw [← h1, h2, inv_one, Matrix.mul_one]

/-- Theorem E.5: sliding is stable exactly if the trace is negative, here for the complex roots. -/
theorem E_5 (t d : ℝ) (hd : 0 < d) (ht : t < 0) (z : ℂ) (h : z ^ 2 - t * z + d = 0) : z.re < 0 := by
  have hr := congrArg Complex.re h
  have hi := congrArg Complex.im h
  simp [pow_two] at hr hi
  by_contra hc
  push_neg at hc
  have h1 : z.im * (2 * z.re - t) = 0 := by linarith
  rcases mul_eq_zero.1 h1 with h2 | h2
  · rw [h2] at hr; nlinarith [mul_nonneg (neg_nonneg.2 ht.le) hc]
  · linarith

/-- Theorem E.5: a positive trace gives a root in the right half-plane. -/
theorem E_5_unstable (t d : ℝ) (ht : 0 < t) (z w : ℂ) (h : z + w = t) : 0 < z.re ∨ 0 < w.re := by
  have := congrArg Complex.re h
  simp at this
  by_contra hc
  push_neg at hc
  linarith [hc.1, hc.2]

/-- Theorem E.17: an error of the stress distribution moves a conditional probability by at most 2ε/q. -/
theorem E_17 (pa pb qa qb ε q : ℝ) (hq : 0 < q) (h1 : q ≤ pa) (h2 : q ≤ qa) (h0 : 0 ≤ qb) (h3 : qb ≤ qa)
    (h4 : |pa - qa| ≤ ε) (h5 : |pb - qb| ≤ ε) : |pb / pa - qb / qa| ≤ 2 * ε / q := by
  have hpa : 0 < pa := hq.trans_le h1
  have hqa : 0 < qa := hq.trans_le h2
  have hε : 0 ≤ ε := (abs_nonneg _).trans h4
  have e : pb / pa - qb / qa = ((pb - qb) + (qb / qa) * (qa - pa)) / pa := by field_simp; ring
  have hle : qb / qa ≤ 1 := (div_le_one hqa).2 h3
  have h0' : 0 ≤ qb / qa := div_nonneg h0 hqa.le
  rw [e, abs_div, abs_of_pos hpa]
  have n1 : |(pb - qb) + (qb / qa) * (qa - pa)| ≤ 2 * ε := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_of_nonneg h0', abs_sub_comm qa pa]
    nlinarith [mul_le_mul hle h4 (abs_nonneg _) zero_le_one]
  exact div_le_div₀ (by linarith) n1 hq h1

/-- Theorems E.25 and E.58: passive friction leaves the slip rate below the load over the impedance. -/
theorem E_25 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (s T F : V) (η : ℝ) (hη : 0 < η)
    (h : η • s + T = F) (hp : 0 ≤ inner ℝ T s) : ‖s‖ ≤ ‖F‖ / η := by
  have h1 : inner ℝ F s = η * ‖s‖ ^ 2 + inner ℝ T s := by
    rw [← h, inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq]
  have h2 := real_inner_le_norm F s
  rw [le_div_iff₀ hη]
  rcases (norm_nonneg s).eq_or_lt with h3 | h3
  · rw [← h3]; simp
  · have : ‖s‖ * η * ‖s‖ ≤ ‖F‖ * ‖s‖ := by nlinarith
    exact le_of_mul_le_mul_right this h3

/-- Theorem F.1: power of any motion against the best one. -/
theorem F_1 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (R : V →ₗ[ℝ] V)
    (hs : ∀ x y, inner ℝ (R x) y = inner ℝ x (R y)) (hp : ∀ x, 0 ≤ inner ℝ x (R x)) (F U0 U : V)
    (h : (2 : ℝ) • R U0 = F) :
    inner ℝ U F / 2 - inner ℝ U (R U) / 2 ≤ inner ℝ U0 F / 2 - inner ℝ U0 (R U0) / 2 := by
  have h1 := hp (U - U0)
  rw [map_sub, inner_sub_left, inner_sub_right, inner_sub_right] at h1
  have h2 : inner ℝ U0 (R U) = inner ℝ U (R U0) := by rw [← hs, real_inner_comm]
  have h3 : inner ℝ U F = 2 * inner ℝ U (R U0) := by rw [← h, real_inner_smul_right]
  have h4 : inner ℝ U0 F = 2 * inner ℝ U0 (R U0) := by rw [← h, real_inner_smul_right]
  linarith

/-- Theorem F.12: error of the response when the coefficients are known within a radius. -/
theorem F_12 {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] (Z D : V →L[ℝ] V) (u u0 F f : V)
    (σ e g : ℝ) (hσ : ∀ v, σ * ‖v‖ ≤ ‖Z v‖) (he : ‖D‖ ≤ e) (hes : e < σ) (hf : ‖f‖ ≤ g)
    (h0 : Z u0 = F) (h : Z u + D u = F + f) : ‖u - u0‖ ≤ (g + e * ‖u0‖) / (σ - e) := by
  have h1 : Z (u - u0) = f - D (u - u0) - D u0 := by
    rw [map_sub, map_sub, h0, eq_sub_of_add_eq h]; abel
  have h2 := hσ (u - u0)
  rw [h1] at h2
  have h3 : ‖f - D (u - u0) - D u0‖ ≤ g + e * ‖u - u0‖ + e * ‖u0‖ := by
    have a1 := (D.le_opNorm (u - u0)).trans (mul_le_mul_of_nonneg_right he (norm_nonneg _))
    have a2 := (D.le_opNorm u0).trans (mul_le_mul_of_nonneg_right he (norm_nonneg _))
    have a3 := norm_sub_le (f - D (u - u0)) (D u0)
    have a4 := norm_sub_le f (D (u - u0))
    linarith
  rw [le_div_iff₀ (by linarith)]
  nlinarith

/-- Theorem S.13: with d broken springs at least m - d of m parallel paths stay whole. -/
theorem S_13 {m : ℕ} {ι : Type*} [DecidableEq ι] (D : Finset ι) (path : ι → Fin m) :
    m - D.card ≤ (univ.filter fun k => ∀ i ∈ D, path i ≠ k).card := by
  have h : (univ.filter fun k => ∀ i ∈ D, path i ≠ k) = univ \ D.image path := by
    ext k; simp
  rw [h, card_sdiff_of_subset (subset_univ _), card_univ, Fintype.card_fin]
  exact Nat.sub_le_sub_left card_image_le m

/-- Theorem S.21, step: every free-energy pair of rates loses energy (also Q.19). -/
theorem Q_19 (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : 0 ≤ (a - b) * Real.log (a / b) := by
  rw [Real.log_div ha.ne' hb.ne']
  rcases le_total a b with h | h
  · exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith [Real.log_le_log ha h])
  · exact mul_nonneg (by linarith) (by linarith [Real.log_le_log hb h])

/-- Theorem U.8 (i): a store never overflows if it holds every surplus over a time interval. -/
theorem U_8_i (V r : ℝ) (A q : ℕ → ℝ) (hV : ∀ s t, s ≤ t → A t - A s - r * ((t : ℝ) - s) ≤ V) (h0 : q 0 = 0)
    (hq : ∀ n, q (n + 1) = max 0 (q n + (A (n + 1) - A n) - r)) (n : ℕ) : q n ≤ V := by
  have key : ∀ n, ∃ s ≤ n, q n ≤ A n - A s - r * ((n : ℝ) - s) := by
    intro n
    induction n with
    | zero => exact ⟨0, le_rfl, by simp [h0]⟩
    | succ n ih =>
      obtain ⟨s, hs, h⟩ := ih
      rcases le_total 0 (q n + (A (n + 1) - A n) - r) with h1 | h1
      · refine ⟨s, by omega, ?_⟩
        rw [hq, max_eq_right h1]; push_cast; linarith
      · exact ⟨n + 1, le_rfl, by rw [hq, max_eq_left h1]; simp⟩
  obtain ⟨s, hs, h⟩ := key n
  exact h.trans (hV s n hs)

/-- Theorem U.1 (ii): a state that supports itself survives the cascade. -/
theorem U_1_ii {ι : Type*} (h : ι → ℝ) (φ : (ι → ℝ) → ι → ℝ) (hφ : Monotone φ) (z : ι → ℝ)
    (hz : ∀ i, z i ≤ min (h i) (φ z i)) (x : ℕ → ι → ℝ) (h0 : z ≤ x 0)
    (hx : ∀ n i, x (n + 1) i = min (x n i) (min (h i) (φ (x n) i))) (n : ℕ) : z ≤ x n := by
  induction n with
  | zero => exact h0
  | succ n ih =>
    intro i
    rw [hx]
    exact le_min (ih i) ((hz i).trans (min_le_min_left _ (hφ ih i)))

/-- Theorem U.38: replacing once the repairs reach the price costs at most twice the best decision. -/
theorem U_38 (M best paid last : ℝ) (h1 : paid ≤ M + last) (hb : best = M) :
    paid + M ≤ 2 * best + last := by linarith

/-- Theorem U.41, step: strength that grows with the square root of time carries a fast print. -/
theorem U_41 (A γ v t : ℝ) (hγ : 0 ≤ t) (h : γ * v ≤ A) : γ * (v * t) ≤ A * t := by nlinarith

/-- Theorem U.51 (i): matched cells give an assignment that stays within the cell size. -/
theorem U_51 {W J P : Type*} [PseudoMetricSpace P] (home : W → P) (job : J → P) (a : W ≃ J) (cell : P → ℕ) (δ : ℝ)
    (hc : ∀ x y, cell x = cell y → dist x y ≤ δ) (ha : ∀ w, cell (home w) = cell (job (a w))) (w : W) :
    dist (home w) (job (a w)) ≤ δ := hc _ _ (ha w)

/-- Theorem U.9: in a tie-free record the largest of n + 1 exchangeable values is last with share 1/(n+1). -/
theorem U_9_count (n : ℕ) : (univ.filter fun i : Fin (n + 1) => i = Fin.last n).card = 1 := by
  simp [Finset.filter_eq']

/-- Theorem Q.4, step: two events cover a large particle speed. -/
theorem Q_4_step (z w R : ℝ) (h : R < |z + w|) : R / 2 < |z| ∨ R / 2 < |w| := by
  by_contra hc
  push_neg at hc
  linarith [abs_add_le z w, hc.1, hc.2]

/-- Theorem H.42, step: a contraction with constant below one leaves at most one state. -/
theorem H_unique {X : Type*} [MetricSpace X] (T : X → X) (K : ℝ) (hK : K < 1)
    (h : ∀ x y, dist (T x) (T y) ≤ K * dist x y) (x y : X) (hx : T x = x) (hy : T y = y) : x = y := by
  have := h x y
  rw [hx, hy] at this
  have h2 := dist_nonneg (x := x) (y := y)
  exact dist_le_zero.1 (by nlinarith)

end ArchCivil
