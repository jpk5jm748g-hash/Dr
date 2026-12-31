import Mathlib
open Finset
namespace ArchCivil

/-- Result 1.1, count: four lines with two bays each; at least three lines keep a bay in 189 of 256 cases. -/
theorem result_1_1_count :
    ((univ : Finset (Fin 4 → Fin 4)).filter
      (fun f => 3 ≤ ((univ : Finset (Fin 4)).filter (fun i => f i ≠ 0)).card)).card = 189 := by
  decide +kernel

/-- Result 1.1, step: the rotation coefficient of a pair with both members is at least 2. -/
theorem result_1_1_phi (i j d : ℝ) (hi : 1 ≤ i) (hj : 1 ≤ j) (hd : 0 ≤ d) (hd1 : d < 1) :
    2 ≤ (4 * i * j - d * (i + j)) / (i + j - d) := by
  have h : 0 < i + j - d := by linarith
  rw [le_div_iff₀ h]
  nlinarith [mul_nonneg (sub_nonneg.2 hi) (sub_nonneg.2 hj),
    mul_nonneg (sub_nonneg.2 hi) hd, mul_nonneg (sub_nonneg.2 hj) hd]

/-- steady level of Result 2.1 -/
noncomputable def level (Q e q Co S x : ℝ) : ℝ := ((Q - e * x) * Co + S) / (Q + e * (q - x))

/-- Result 2.1: with S > e q Co the room (x = 0) is best. -/
theorem result_2_1_room (Q e q Co S x : ℝ) (hQ : 0 < Q) (he : 0 ≤ e) (hx : 0 ≤ x) (hxq : x ≤ q)
    (hS : e * q * Co ≤ S) : level Q e q Co S 0 ≤ level Q e q Co S x := by
  unfold level
  have h1 : 0 < Q + e * (q - 0) := by nlinarith
  have h2 : 0 < Q + e * (q - x) := by nlinarith [mul_nonneg he (sub_nonneg.2 hxq)]
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_nonneg (mul_nonneg he hx) (sub_nonneg.2 hS)]

/-- Result 2.1: with S < e q Co the outdoor stream (x = q) is best. -/
theorem result_2_1_outdoor (Q e q Co S x : ℝ) (hQ : 0 < Q) (he : 0 ≤ e) (hxq : x ≤ q)
    (hS : S ≤ e * q * Co) : level Q e q Co S q ≤ level Q e q Co S x := by
  unfold level
  have h1 : 0 < Q + e * (q - q) := by simpa using hQ
  have h2 : 0 < Q + e * (q - x) := by nlinarith [mul_nonneg he (sub_nonneg.2 hxq)]
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_nonneg (mul_nonneg he (sub_nonneg.2 hxq)) (sub_nonneg.2 hS)]

/-- Result 2.1: at equality every split gives Co. -/
theorem result_2_1_equal (Q e q Co x : ℝ) (h : Q + e * (q - x) ≠ 0) :
    level Q e q Co (e * q * Co) x = Co := by
  unfold level
  rw [div_eq_iff h]; ring

/-- Result 4.2, second bound: stored energy limits the link force. -/
theorem result_4_2 (k d r U : ℝ) (hk : 0 < k) (hr : 0 < r) (h : k * d ^ 2 / (2 * r) ≤ U) :
    k * |d| ≤ Real.sqrt (2 * k * r * U) := by
  apply Real.le_sqrt_of_sq_le
  rw [mul_pow, sq_abs]
  have h2 : k * d ^ 2 ≤ U * (2 * r) := by rwa [div_le_iff₀ (by positivity)] at h
  nlinarith [mul_le_mul_of_nonneg_left h2 hk.le]

/-- Result 5.1 and Theorem D.2: at the absorber frequency the numerator is zero and the denominator is not. -/
theorem result_5_1 (m c k ma ka w : ℂ) (hka : ka ≠ 0) (hw : ma * w ^ 2 = ka) :
    (k + c * (Complex.I * w)) * (ma * (Complex.I * w) ^ 2 + ka) = 0 ∧
    (m * (Complex.I * w) ^ 2 + c * (Complex.I * w) + k + ka) * (ma * (Complex.I * w) ^ 2 + ka) - ka ^ 2 ≠ 0 := by
  have h : ma * (Complex.I * w) ^ 2 + ka = 0 := by
    rw [mul_pow, Complex.I_sq]; linear_combination -hw
  rw [h]
  constructor
  · simp
  · simp [hka]

/-- Result 6.2: some coordinate direction carries at most a third of the trace. -/
theorem result_6_2 {m : ℕ} (K : ℝ) (A : Fin m → ℝ) (n : Fin m → Fin 3 → ℝ)
    (hn : ∀ j, ∑ i, (n j i) ^ 2 = 1) :
    ∃ i : Fin 3, ∑ j, K * A j * (n j i) ^ 2 ≤ K * (∑ j, A j) / 3 := by
  by_contra hcon
  push_neg at hcon
  have hs : ∑ i : Fin 3, ∑ j, K * A j * (n j i) ^ 2 = K * ∑ j, A j := by
    rw [sum_comm, mul_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [← mul_sum, hn, mul_one]
  have : ∑ _i : Fin 3, K * (∑ j, A j) / 3 < ∑ i : Fin 3, ∑ j, K * A j * (n j i) ^ 2 :=
    sum_lt_sum_of_nonempty univ_nonempty fun i _ => hcon i
  rw [hs] at this
  simp at this
  linarith

/-- Result 7.1: a moment that is odd and invariant under the half turn vanishes when the half turn reverses the flow. -/
theorem result_7_1 {V : Type*} [AddCommGroup V] (M : V → ℝ) (R : V → V) (u : V)
    (hR : ∀ v, M (R v) = M v) (hodd : ∀ v, M (-v) = -M v) (hu : R u = -u) : M u = 0 := by
  have h := hR u
  rw [hu, hodd] at h
  linarith

/-- Result 7.2: energy bound on every linear output (energy inner product). -/
theorem result_7_2 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (l q qs : V) (e : ℝ)
    (h : ‖q - qs‖ ^ 2 ≤ e) :
    |inner ℝ l q| ≤ |inner ℝ l qs| + Real.sqrt (‖l‖ ^ 2 * e) := by
  have h1 : inner ℝ l q = inner ℝ l qs + inner ℝ l (q - qs) := by
    rw [← inner_add_right]; simp
  have h2 : |inner ℝ l (q - qs)| ≤ ‖l‖ * ‖q - qs‖ := abs_real_inner_le_norm _ _
  have h3 : ‖l‖ * ‖q - qs‖ ≤ Real.sqrt (‖l‖ ^ 2 * e) := by
    apply Real.le_sqrt_of_sq_le
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_left h (sq_nonneg _)
  rw [h1]
  exact (abs_add_le _ _).trans (by linarith)

/-- stock after n days of draw d with retention r (Result 8.1) -/
def stock (r d z0 : ℝ) : ℕ → ℝ
  | 0 => z0
  | n + 1 => r * stock r d z0 n - d

theorem stock_closed (r d z0 : ℝ) (hr : 0 < r) (n : ℕ) :
    stock r d z0 n = r ^ n * (z0 - d * ∑ i ∈ range n, (r⁻¹) ^ (i + 1)) := by
  induction n with
  | zero => simp [stock]
  | succ n ih =>
    rw [stock, ih, sum_range_succ]
    have : r ^ (n + 1) * (r⁻¹) ^ (n + 1) = 1 := by
      rw [← mul_pow, mul_inv_cancel₀ hr.ne', one_pow]
    linear_combination d * this

/-- Result 8.1: all draws up to day n succeed exactly if the opening stock covers the discounted demand. -/
theorem result_8_1 (r d z0 : ℝ) (hr : 0 < r) (hd : 0 ≤ d) (n : ℕ) :
    (∀ j ≤ n, 0 ≤ stock r d z0 j) ↔ d * ∑ i ∈ range n, (r⁻¹) ^ (i + 1) ≤ z0 := by
  constructor
  · intro h
    have := h n le_rfl
    rw [stock_closed r d z0 hr] at this
    have h2 := nonneg_of_mul_nonneg_right this (pow_pos hr n)
    linarith
  · intro h j hj
    rw [stock_closed r d z0 hr]
    refine mul_nonneg (pow_pos hr j).le ?_
    have : ∑ i ∈ range j, (r⁻¹) ^ (i + 1) ≤ ∑ i ∈ range n, (r⁻¹) ^ (i + 1) :=
      sum_le_sum_of_subset_of_nonneg (range_mono hj) fun i _ _ => by positivity
    nlinarith [mul_le_mul_of_nonneg_left this hd]

/-- one day of full production changes the deficit e (Result 8.2) -/
noncomputable def recover (r c : ℝ) (e : ℝ) : ℝ := max 0 (r * e + c)

theorem recover_iter (r c e0 : ℝ) (hr : 0 ≤ r) (he : 0 ≤ e0) (m : ℕ) :
    (recover r c)^[m] e0 = max 0 (r ^ m * e0 + c * ∑ i ∈ range m, r ^ i) := by
  induction m with
  | zero => simp [he]
  | succ m ih =>
    rw [Function.iterate_succ_apply', ih, recover]
    have hs : ∑ i ∈ range (m + 1), r ^ i = r * ∑ i ∈ range m, r ^ i + 1 := by
      rw [sum_range_succ', mul_sum]; simp [pow_succ, mul_comm]
    have hA : 0 ≤ ∑ i ∈ range m, r ^ i := sum_nonneg fun i _ => pow_nonneg hr i
    set A := ∑ i ∈ range m, r ^ i with hAdef
    have key : r ^ (m + 1) * e0 + c * (r * A + 1) = r * (r ^ m * e0 + c * A) + c := by ring
    rw [hs, key]
    rcases le_total 0 (r ^ m * e0 + c * A) with h | h
    · rw [max_eq_right h]
    · rw [max_eq_left h]
      rcases le_total c 0 with hc | hc
      · rw [max_eq_left (by linarith), max_eq_left (by nlinarith [mul_nonneg hr (neg_nonneg.2 h)])]
      · have h0 : r ^ m * e0 + c * A = 0 :=
          le_antisymm h (add_nonneg (mul_nonneg (pow_nonneg hr m) he) (mul_nonneg hc hA))
        rw [h0]

/-- Result 8.2: m days restore the store exactly if r L A_m ≥ u A_{n+m}. -/
theorem result_8_2 (r u L : ℝ) (hr : 0 ≤ r) (hu : 0 ≤ u) (n m : ℕ) :
    (recover r (u - r * L))^[m] (u * ∑ i ∈ range n, r ^ i) = 0 ↔
      u * ∑ i ∈ range (n + m), r ^ i ≤ r * L * ∑ i ∈ range m, r ^ i := by
  have hA : 0 ≤ ∑ i ∈ range n, r ^ i := sum_nonneg fun i _ => pow_nonneg hr i
  rw [recover_iter r _ _ hr (mul_nonneg hu hA)]
  have hs : ∑ i ∈ range (n + m), r ^ i = ∑ i ∈ range m, r ^ i + r ^ m * ∑ i ∈ range n, r ^ i := by
    rw [add_comm n m, sum_range_add, mul_sum]
    simp [pow_add]
  rw [hs, max_eq_left_iff]
  constructor <;> intro h <;> nlinarith

/-- Result 9.1: delivery of a serial bank in N periods. -/
theorem result_9_1 (S w : ℕ → ℝ) (C a : ℝ) (h0 : S 0 ≤ C) (hS : ∀ k, 0 ≤ S k)
    (hstep : ∀ k, S (k + 1) ≤ S k + a - w k) (N : ℕ) : ∑ k ∈ range N, w k ≤ C + N * a := by
  have h : ∀ N : ℕ, S N + ∑ k ∈ range N, w k ≤ C + N * a := by
    intro N
    induction N with
    | zero => simpa using h0
    | succ N ih => rw [sum_range_succ]; push_cast; linarith [hstep N]
  linarith [h N, hS N]

/-- Result 10.1 and Theorem U.1: every cascade stays at or above a consistent state. -/
theorem result_10_1 {ι : Type*} (h z : ι → ℝ) (φ : ι → (ι → ℝ) → ℝ) (hφ : ∀ i, Monotone (φ i))
    (hz1 : ∀ i, z i ≤ 1) (hh : ∀ i, z i ≤ h i) (hc : ∀ i, z i ≤ φ i z)
    (x : ℕ → ι → ℝ) (h0 : ∀ i, x 0 i = 1)
    (hstep : ∀ n i, x (n + 1) i = x n i ∨ x (n + 1) i = min (h i) (φ i (x n))) :
    ∀ n i, z i ≤ x n i := by
  intro n
  induction n with
  | zero => intro i; rw [h0]; exact hz1 i
  | succ n ih =>
    intro i
    rcases hstep n i with e | e
    · rw [e]; exact ih i
    · rw [e]; exact le_min (hh i) ((hc i).trans (hφ i ih))

/-- Result 10.2 and Theorem U.8 (i), time steps: a store of volume V never overflows. -/
theorem result_10_2 (a c : ℕ → ℝ) (r V : ℝ) (hV : 0 ≤ V) (h0 : c 0 = 0)
    (hstep : ∀ k, c (k + 1) = max 0 (c k + a k - r))
    (hD : ∀ s t, s ≤ t → ∑ k ∈ Ico s t, (a k - r) ≤ V) (t : ℕ) : c t ≤ V := by
  have key : ∀ t, ∃ s ≤ t, c t ≤ ∑ k ∈ Ico s t, (a k - r) := by
    intro t
    induction t with
    | zero => exact ⟨0, le_rfl, by simp [h0]⟩
    | succ t ih =>
      obtain ⟨s, hs, hle⟩ := ih
      rw [hstep]
      rcases le_total 0 (c t + a t - r) with h | h
      · refine ⟨s, by omega, ?_⟩
        rw [max_eq_right h, sum_Ico_succ_top hs]; linarith
      · exact ⟨t + 1, le_rfl, by rw [max_eq_left h]; simp⟩
  obtain ⟨s, hs, hle⟩ := key t
  exact hle.trans (hD s t hs)

end ArchCivil
