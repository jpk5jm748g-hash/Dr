import Mathlib
namespace NWO
open Finset BigOperators

/-- Theorem 79.42(i) for finitely many outcomes: the chances of being the busiest hour are a slope of the mean highest load. -/
theorem chance_is_slope {Ω κ : Type*} [Fintype Ω] [Fintype κ] [Nonempty κ] [DecidableEq κ] (π : Ω → ℝ)
    (hπ : ∀ o, 0 ≤ π o) (L : Ω → κ → ℝ) (X Z : κ → ℝ) (b : Ω → κ) (hb : ∀ o k, L o k + X k ≤ L o (b o) + X (b o)) :
    ∑ o, π o * univ.sup' univ_nonempty (fun k => L o k + X k)
        + ∑ k, (∑ o ∈ univ.filter (fun o => b o = k), π o) * Z k
      ≤ ∑ o, π o * univ.sup' univ_nonempty (fun k => L o k + (X k + Z k)) := by
  have e : ∑ k, (∑ o ∈ univ.filter (fun o => b o = k), π o) * Z k = ∑ o, π o * Z (b o) := by
    rw [← sum_fiberwise univ b]
    refine sum_congr rfl (fun k _ => ?_)
    rw [sum_mul]
    refine sum_congr rfl (fun o ho => ?_)
    rw [(mem_filter.mp ho).2]
  rw [e, ← sum_add_distrib]
  refine sum_le_sum (fun o _ => ?_)
  rw [← mul_add]
  refine mul_le_mul_of_nonneg_left ?_ (hπ o)
  have h1 : univ.sup' univ_nonempty (fun k => L o k + X k) ≤ L o (b o) + X (b o) :=
    sup'_le _ _ (fun k _ => hb o k)
  have h2 : L o (b o) + (X (b o) + Z (b o)) ≤ univ.sup' univ_nonempty (fun k => L o k + (X k + Z k)) :=
    le_sup' (fun k => L o k + (X k + Z k)) (mem_univ (b o))
  linarith

/-- Theorem 79.42(ii), summation by parts: a rule with the shares `φ` is the sum of the rules for the `N` busiest hours. -/
theorem mixture (φ g : ℕ → ℝ) (K : ℕ) :
    ∑ n ∈ range K, φ n * g n
      = ∑ N ∈ range K, (φ N - φ (N + 1)) * ∑ n ∈ range (N + 1), g n + φ K * ∑ n ∈ range K, g n := by
  induction K with
  | zero => simp
  | succ K ih => rw [sum_range_succ, ih, sum_range_succ (fun N => (φ N - φ (N + 1)) * _), sum_range_succ g K]; ring

/-- The weights of the mixture add up to the whole. -/
theorem mixture_weights (φ : ℕ → ℝ) (K : ℕ) (h : φ K = 0) :
    ∑ N ∈ range K, ((N : ℝ) + 1) * (φ N - φ (N + 1)) = ∑ n ∈ range K, φ n := by
  have := mixture φ (fun _ => 1) K
  simp only [mul_one, sum_const, card_range, nsmul_eq_mul, h, zero_mul, add_zero] at this
  rw [this]
  exact sum_congr rfl (fun N _ => by push_cast; ring)

/-- Theorem 79.42(iii): the advantage is linear in the pattern of use. -/
theorem mixture_of_homes {ι κ : Type*} [Fintype ι] [Fintype κ] (w : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (x : ι → κ → ℝ)
    (a : κ → ℝ) (h : ∀ i, 0 ≤ ∑ k, x i k * a k) : 0 ≤ ∑ k, (∑ i, w i * x i k) * a k := by
  have : ∑ k, (∑ i, w i * x i k) * a k = ∑ i, w i * ∑ k, x i k * a k := by
    simp_rw [sum_mul, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl (fun i _ => sum_congr rfl (fun k _ => by ring))
  rw [this]
  exact sum_nonneg (fun i _ => mul_nonneg (hw i) (h i))

/-- Felt gains: losses weigh `l`. -/
noncomputable def felt (l d : ℝ) : ℝ := if 0 ≤ d then d else l * d

theorem felt_eq (l d : ℝ) : felt l d = d - (l - 1) * max 0 (-d) := by
  unfold felt
  split_ifs with h
  · rw [max_eq_left (by linarith)]; ring
  · rw [max_eq_right (by linarith [not_le.mp h])]; ring

/-- Theorem 79.47(i) in full. -/
theorem felt_total (x r : ℕ → ℝ) (α l : ℝ) (ha : α ≠ 0) (h : ∀ t, r (t + 1) = (1 - α) * r t + α * x t) (T : ℕ) :
    ∑ t ∈ range T, felt l (x t - r t) = (r T - r 0) / α - (l - 1) * ∑ t ∈ range T, max 0 (r t - x t) := by
  have e : ∑ t ∈ range T, (x t - r t) = (r T - r 0) / α := by
    induction T with
    | zero => simp
    | succ n ih => rw [sum_range_succ, ih, h n]; field_simp; ring
  rw [← e, mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl (fun t _ => ?_)
  rw [felt_eq, neg_sub]

/-- Theorem 79.47(ii): with a ceiling `Y` nothing brings more than `(Y - r 0)/α`. -/
theorem felt_ceiling (x r : ℕ → ℝ) (α l Y : ℝ) (h0 : 0 < α) (h1 : α ≤ 1) (hl : 1 ≤ l)
    (h : ∀ t, r (t + 1) = (1 - α) * r t + α * x t) (hY : ∀ t, x t ≤ Y) (hr : r 0 ≤ Y) (T : ℕ) :
    ∑ t ∈ range T, felt l (x t - r t) ≤ (Y - r 0) / α := by
  have b : ∀ t, r t ≤ Y := by
    intro t
    induction t with
    | zero => exact hr
    | succ n ih => rw [h n]; nlinarith [hY n]
  rw [felt_total x r α l h0.ne' h T]
  have p : 0 ≤ (l - 1) * ∑ t ∈ range T, max 0 (r t - x t) :=
    mul_nonneg (by linarith) (sum_nonneg (fun t _ => le_max_left _ _))
  have : (r T - r 0) / α ≤ (Y - r 0) / α := by
    apply div_le_div_of_nonneg_right _ h0.le
    linarith [b T]
  linarith

/-- Theorem 79.47(iv): the same is felt in every period exactly on a straight line. -/
theorem felt_same (x r : ℕ → ℝ) (α f : ℝ) (h : ∀ t, r (t + 1) = (1 - α) * r t + α * x t) :
    (∀ t, x t - r t = f) ↔ ∀ t, x t = r 0 + f * (1 + α * t) := by
  constructor
  · intro hf
    have hr : ∀ t : ℕ, r t = r 0 + α * f * t := by
      intro t
      induction t with
      | zero => simp
      | succ n ih => rw [h n]; push_cast; linear_combination ih + α * hf n
    intro t; linear_combination hf t + hr t
  · intro hx
    have hr : ∀ t : ℕ, r t = r 0 + α * f * t := by
      intro t
      induction t with
      | zero => simp
      | succ n ih => rw [h n, hx n]; push_cast; linear_combination (1 - α) * ih
    intro t; rw [hx t, hr t]; ring

/-- Theorem 79.49(iii): on a path that never falls nobody ever has less than she is used to. -/
theorem never_below (x r : ℕ → ℝ) (α : ℝ) (h0 : 0 ≤ α) (h1 : α ≤ 1) (h : ∀ t, r (t + 1) = (1 - α) * r t + α * x t)
    (hx : ∀ t, x t ≤ x (t + 1)) (hr : r 0 ≤ x 0) : ∀ t, r t ≤ x t := by
  intro t
  induction t with
  | zero => exact hr
  | succ n ih => rw [h n]; nlinarith [hx n]

end NWO
