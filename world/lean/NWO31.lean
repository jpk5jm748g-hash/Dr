/- Formal proofs: statements of Chapters 59, 70 and 74 to 78. -/
import Mathlib
import NWO28
open Finset

namespace NWO31

/-- Longer service, fewer people (Chapter 70). -/
theorem service (S a T T' : ℝ) (hS : 0 < S) (ha : 0 < a) (h1 : a < T) (h2 : T < T') :
    S / (T' - a) < S / (T - a) ∧ S * T' / (T' - a) < S * T / (T - a) := by
  constructor
  · exact div_lt_div_of_pos_left hS (by linarith) (by linarith)
  · rw [div_lt_div_iff₀ (by linarith) (by linarith)]
    nlinarith [mul_pos hS ha, mul_pos (mul_pos hS ha) (sub_pos.2 h2)]

/-- Buying the rival of tomorrow (Chapter 70). -/
theorem rival (m d e : ℝ) : (∃ P, e ≤ P ∧ d ≤ m - P) ↔ d + e ≤ m := by
  constructor
  · rintro ⟨P, h1, h2⟩; linarith
  · intro h; exact ⟨e, le_rfl, by linarith⟩

/-- How long an advantage lasts (Chapter 70): the variance of the logarithm of incomes. -/
theorem advantage (ρ s : ℝ) (h0 : 0 ≤ ρ) (h1 : ρ < 1) (v : ℕ → ℝ)
    (hv : ∀ k, v (k+1) = ρ ^ 2 * v k + s) :
    Filter.Tendsto v Filter.atTop (nhds (s / (1 - ρ ^ 2))) := by
  have h2 : ρ ^ 2 < 1 := by nlinarith
  have hp : (1 - ρ ^ 2) ≠ 0 := by linarith
  have e : ∀ k, v k = (ρ ^ 2) ^ k * (v 0 - s / (1 - ρ ^ 2)) + s / (1 - ρ ^ 2) := by
    intro k
    induction k with
    | zero => simp
    | succ m ih =>
      have hc : s / (1 - ρ ^ 2) * (1 - ρ ^ 2) = s := div_mul_cancel₀ s hp
      rw [hv m, ih, pow_succ]
      linear_combination -hc
  have h3 := (tendsto_pow_atTop_nhds_zero_of_lt_one (by positivity : 0 ≤ ρ ^ 2) h2).mul_const
    (v 0 - s / (1 - ρ ^ 2))
  have h4 := h3.add_const (s / (1 - ρ ^ 2))
  rw [zero_mul, zero_add] at h4
  exact h4.congr fun k => (e k).symm

/-- Can happiness be added up? (Chapter 70): d j > 0 is the increase of the scale at step j and a j
the share of group A that reaches it less that of group B. -/
theorem every_scale {n : ℕ} (a : Fin n → ℝ) :
    (∀ d : Fin n → ℝ, (∀ j, 0 < d j) → 0 < ∑ j, a j * d j) ↔ (∀ j, 0 ≤ a j) ∧ ∃ j, 0 < a j := by
  constructor
  · intro H
    have h0 : ∀ j, 0 ≤ a j := by
      intro i
      by_contra hneg
      push_neg at hneg
      let A : ℝ := ∑ j, |a j|
      have hA : 0 ≤ A := Finset.sum_nonneg fun _ _ => abs_nonneg _
      let t : ℝ := (A + 1) / (-a i) + 1
      have ht : 1 < t := by
        have : 0 < (A + 1) / (-a i) := div_pos (by linarith) (by linarith)
        simp only [t]; linarith
      have h1 := H (fun j => if j = i then t else 1) (fun j => by
        show 0 < (if j = i then t else 1)
        split_ifs <;> linarith)
      have h2 : ∑ j, a j * (if j = i then t else 1) = ∑ j, a j + a i * (t - 1) := by
        have : ∀ j, a j * (if j = i then t else 1) = a j + if j = i then a j * (t - 1) else 0 := by
          intro j; split_ifs <;> ring
        simp only [this, Finset.sum_add_distrib, Finset.sum_ite_eq', mem_univ, if_true]
      have h3 : ∑ j, a j ≤ A := Finset.sum_le_sum fun j _ => le_abs_self _
      have h4 : a i * (t - 1) = -(A + 1) := by
        simp only [t]
        have h7 : (A + 1) / (-a i) * (-a i) = A + 1 := div_mul_cancel₀ _ (by linarith)
        linear_combination -h7
      rw [h2, h4] at h1
      linarith
    refine ⟨h0, ?_⟩
    by_contra hno
    push_neg at hno
    have := H (fun _ => 1) (fun _ => one_pos)
    have h5 : ∑ j, a j * 1 ≤ 0 := Finset.sum_nonpos fun j _ => by rw [mul_one]; exact hno j
    linarith
  · rintro ⟨h0, j, hj⟩ d hd
    exact Finset.sum_pos' (fun i _ => mul_nonneg (h0 i) (hd i).le) ⟨j, mem_univ j, mul_pos hj (hd j)⟩

/-- How sure a comparison of happiness is (Chapter 70). -/
theorem limited_scales {n : ℕ} (a : Fin n → ℝ) (κ : ℝ) (hκ : 1 ≤ κ) :
    (∀ (d : Fin n → ℝ) (m : ℝ), 0 < m → (∀ j, m ≤ d j ∧ d j ≤ κ * m) → 0 < ∑ j, a j * d j) ↔
      κ * ∑ j, max (-a j) 0 < ∑ j, max (a j) 0 := by
  constructor
  · intro H
    have h1 := H (fun j => if 0 ≤ a j then 1 else κ) 1 one_pos (fun j => by
      show 1 ≤ (if 0 ≤ a j then 1 else κ) ∧ (if 0 ≤ a j then 1 else κ) ≤ κ * 1
      split_ifs <;> constructor <;> linarith)
    have h2 : ∑ j, a j * (if 0 ≤ a j then 1 else κ)
        = ∑ j, max (a j) 0 - κ * ∑ j, max (-a j) 0 := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro j _
      split_ifs with h
      · rw [max_eq_left h, max_eq_right (by linarith)]; ring
      · push_neg at h
        rw [max_eq_right h.le, max_eq_left (by linarith)]; ring
    linarith
  · intro H d m hm hd
    have h1 : m * (∑ j, max (a j) 0 - κ * ∑ j, max (-a j) 0) ≤ ∑ j, a j * d j := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.mul_sum]
      apply Finset.sum_le_sum
      intro j _
      rcases le_total 0 (a j) with h | h
      · rw [max_eq_left h, max_eq_right (by linarith)]; nlinarith [(hd j).1]
      · rw [max_eq_right h, max_eq_left (by linarith)]; nlinarith [(hd j).2]
    have : 0 < m * (∑ j, max (a j) 0 - κ * ∑ j, max (-a j) 0) := mul_pos hm (by linarith)
    linarith

/-- A public number from private answers (Chapter 70): each answer is turned round with
probability f. The estimate is right on average, and an answer moves the odds by (1-f)/f at most. -/
theorem private_answers (f θ : ℝ) (h0 : 0 < f) (h1 : f < 1 / 2) :
    (((1 - f) * θ + f * (1 - θ)) - f) / (1 - 2 * f) = θ ∧
    ∀ p q : ℝ, 0 < p → 0 < q → (p * (1 - f)) / (q * f) = (p / q) * ((1 - f) / f) := by
  constructor
  · rw [div_eq_iff (by linarith)]; ring
  · intro p q hp hq; field_simp

/-- The heap (Chapter 74): steps that are not noticed add up, and a fixed record stops this. -/
theorem heap (ε : ℝ) (hε : 0 < ε) (n : ℕ) :
    (∃ x : ℕ → ℝ, (∀ k, x k - x (k+1) ≤ ε) ∧ x 0 - x n = n * ε) ∧
    ∀ x : ℕ → ℝ, (∀ k, x 0 - x k ≤ ε) → ∀ k, x 0 - x k ≤ ε := by
  refine ⟨⟨fun k => -(k * ε), fun k => ?_, ?_⟩, fun x h => h⟩
  · push_cast; linarith
  · simp

/-- Adding instead of ranking (Chapter 74): complete, transitive, unanimous. -/
theorem adding {n : ℕ} {A : Type} (u : Fin n → A → ℝ) :
    let R : A → A → Prop := fun x y => ∑ i, u i y ≤ ∑ i, u i x
    (∀ x y, R x y ∨ R y x) ∧ (∀ x y z, R x y → R y z → R x z) ∧
      (∀ x y, (∀ i, u i y ≤ u i x) → R x y) ∧
      (0 < n → ∀ x y, (∀ i, u i y < u i x) → R x y ∧ ¬ R y x) := by
  intro R
  refine ⟨fun x y => (le_total _ _).symm.imp id id |>.elim Or.inl Or.inr, fun x y z h1 h2 => le_trans h2 h1,
    fun x y h => Finset.sum_le_sum fun i _ => h i, fun hn x y h => ?_⟩
  have : ∑ i, u i y < ∑ i, u i x :=
    Finset.sum_lt_sum_of_nonempty ⟨⟨0, hn⟩, mem_univ _⟩ fun i _ => h i
  exact ⟨this.le, not_le.2 this⟩

/-- The same for everybody (Chapter 75): the Gini coefficient falls by the factor μ/(μ+λ). -/
theorem gini {n : ℕ} (x : Fin n → ℝ) (μ l : ℝ) (hμ : 0 < μ) (hl : 0 < l) :
    (∑ i, ∑ j, |(x i + l) - (x j + l)|) / (2 * n ^ 2 * (μ + l))
      = μ / (μ + l) * ((∑ i, ∑ j, |x i - x j|) / (2 * n ^ 2 * μ)) := by
  have e : ∀ i j, (x i + l) - (x j + l) = x i - x j := fun i j => by ring
  simp only [e]
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  · have : (0:ℝ) < n := by exact_mod_cast hn
    have h2 : 0 < μ + l := by linarith
    field_simp; ring

/-- Beliefs that cannot be milked (Chapter 75): either some probabilities explain the prices of all
bets, or a bundle of bets loses in every state, and not both. X j ω - q j is what bet j brings. -/
theorem no_sure_loss {J Ω : Type} [Fintype J] [Fintype Ω] [Nonempty Ω] (X : J → Ω → ℝ) (q : J → ℝ) :
    ((∃ π : Ω → ℝ, (∀ ω, 0 ≤ π ω) ∧ ∑ ω, π ω = 1 ∧ ∀ j, ∑ ω, π ω * X j ω = q j) ∨
      ∃ y : J → ℝ, ∀ ω, 0 < ∑ j, y j * (X j ω - q j)) ∧
    ¬ ((∃ π : Ω → ℝ, (∀ ω, 0 ≤ π ω) ∧ ∑ ω, π ω = 1 ∧ ∀ j, ∑ ω, π ω * X j ω = q j) ∧
      ∃ y : J → ℝ, ∀ ω, 0 < ∑ j, y j * (X j ω - q j)) := by
  classical
  constructor
  · by_cases h : ∃ y : J → ℝ, ∀ ω, 0 < ∑ j, y j * (X j ω - q j)
    · exact Or.inr h
    · left
      push_neg at h
      obtain ⟨π, p0, p1, p2⟩ := NWO28.weights_any (Set.univ : Set (J → ℝ)) Set.univ_nonempty
        convex_univ (fun ω y => ∑ j, y j * (X j ω - q j)) (fun ω =>
          NWO28.concave_of_affine convex_univ _ (by
            intro x y a b _
            simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.mul_sum,
              ← Finset.sum_add_distrib]
            apply Finset.sum_congr rfl; intro j _; ring)) 0 (fun y _ => h y)
      refine ⟨π, p0, p1, fun j => ?_⟩
      have e : ∀ s : ℝ, ∑ ω, π ω * ∑ i, (if i = j then s else 0) * (X i ω - q i)
          = s * (∑ ω, π ω * X j ω - q j) := by
        intro s
        have : ∀ ω, π ω * ∑ i, (if i = j then s else 0) * (X i ω - q i)
            = s * (π ω * X j ω) - s * q j * π ω := by
          intro ω
          simp only [ite_mul, zero_mul, Finset.sum_ite_eq', mem_univ, if_true]; ring
        simp only [this, Finset.sum_sub_distrib, ← Finset.mul_sum, p1]; ring
      have h1 := p2 (fun i => if i = j then 1 else 0) trivial
      have h2 := p2 (fun i => if i = j then -1 else 0) trivial
      rw [e 1] at h1; rw [e (-1)] at h2
      linarith
  · rintro ⟨⟨π, p0, p1, p2⟩, y, hy⟩
    have h1 : ∑ ω, π ω * ∑ j, y j * (X j ω - q j) = 0 := by
      have : ∀ ω, π ω * ∑ j, y j * (X j ω - q j) = ∑ j, y j * (π ω * X j ω - q j * π ω) := by
        intro ω; rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro j _; ring
      simp only [this]
      rw [Finset.sum_comm]
      apply Finset.sum_eq_zero
      intro j _
      rw [← Finset.mul_sum, Finset.sum_sub_distrib, p2 j, ← Finset.mul_sum, p1]; ring
    have h2 : ∃ ω, 0 < π ω := by
      by_contra hno
      push_neg at hno
      have : ∑ ω, π ω ≤ 0 := Finset.sum_nonpos fun ω _ => hno ω
      linarith
    obtain ⟨ω, hω⟩ := h2
    have h3 : 0 < ∑ ω, π ω * ∑ j, y j * (X j ω - q j) :=
      Finset.sum_pos' (fun ω _ => mul_nonneg (p0 ω) (hy ω).le) ⟨ω, mem_univ ω, mul_pos hω (hy ω)⟩
    linarith

/-- Newcomb's boxes (Chapter 75), parts (i) and (ii). -/
theorem boxes (a M K : ℝ) (hM : 0 < M) :
    ((1 - a) * M + K < a * M ↔ 1 / 2 + K / (2 * M) < a) ∧ ∀ box : ℝ, (box + K) - box = K := by
  constructor
  · have e : 1 / 2 + K / (2 * M) = (M + K) / (2 * M) := by field_simp
    rw [e, div_lt_iff₀ (by linarith)]
    constructor <;> intro h <;> linarith
  · intro box; ring

/-- Your friends have more friends (Chapter 76), part (i): v is the mean of the squares less μ². -/
theorem friends {n : ℕ} (hn : 0 < n) (d : Fin n → ℝ) (μ v : ℝ) (hμ : 0 < μ)
    (h1 : ∑ i, d i = n * μ) (h2 : ∑ i, d i ^ 2 = n * (v + μ ^ 2)) :
    ∑ i, (d i / ∑ j, d j) * d i = μ + v / μ := by
  have hnR : (0:ℝ) < n := by exact_mod_cast hn
  have e : ∀ i, (d i / ∑ j, d j) * d i = d i ^ 2 / ∑ j, d j := fun i => by ring
  simp only [e]
  rw [← Finset.sum_div, h1, h2]
  field_simp; ring

/-- Beyond reasonable doubt (Chapter 76), part (i): a wrong conviction is r times as bad as a wrong
acquittal, and P is the probability of guilt. -/
theorem doubt (r P : ℝ) (hr : 0 < r) : r * (1 - P) ≤ P ↔ r / (1 + r) ≤ P := by
  rw [div_le_iff₀ (by linarith)]
  constructor <;> intro h <;> linarith

/-- One school for all (Chapter 76): the largest distance is least in the middle of the ends. -/
theorem school (a b : ℝ) (hab : a ≤ b) (s : ℝ) :
    max |(a + b) / 2 - a| |(a + b) / 2 - b| ≤ max |s - a| |s - b| := by
  have h1 : |(a + b) / 2 - a| = (b - a) / 2 := by rw [abs_of_nonneg (by linarith)]; ring
  have h2 : |(a + b) / 2 - b| = (b - a) / 2 := by rw [abs_of_nonpos (by linarith)]; ring
  rw [h1, h2, max_self]
  have h3 := le_abs_self (s - a)
  have h4 := neg_abs_le (s - b)
  rcases le_total s ((a + b) / 2) with h | h
  · exact le_max_of_le_right (by linarith)
  · exact le_max_of_le_left (by linarith)

/-- Only the majority (Chapter 78), May's theorem: f a b is the verdict with a votes for x and b for
y, 1 for x, -1 for y, 0 for a tie. The rule treats x and y alike and follows each step to x. -/
theorem majority (n : ℕ) (f : ℕ → ℕ → ℤ) (val : ∀ a b, f a b = 1 ∨ f a b = 0 ∨ f a b = -1)
    (neutral : ∀ a b, f b a = -f a b) (up : ∀ a b, a + 1 + b ≤ n → 0 ≤ f a b → f (a+1) b = 1) :
    ∀ a b, a + b ≤ n → (a = b → f a b = 0) ∧ (b < a → f a b = 1) ∧ (a < b → f a b = -1) := by
  have tie : ∀ a, f a a = 0 := fun a => by have := neutral a a; omega
  have win : ∀ k b, b + k + 1 + b ≤ n → f (b + k + 1) b = 1 := by
    intro k
    induction k with
    | zero => intro b h; exact up b b (by omega) (by rw [tie b])
    | succ m ih =>
      intro b h
      have h1 := ih b (by omega)
      exact up (b + m + 1) b (by omega) (by rw [h1]; norm_num)
  intro a b h
  refine ⟨fun e => by rw [e]; exact tie b, fun e => ?_, fun e => ?_⟩
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_lt e
    exact win k b (by omega)
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_lt e
    rw [neutral (a + k + 1) a, win k a (by omega)]

/-- Vetoes (Chapter 78), part (ii): with payments the sum decides. -/
theorem vetoes {k : ℕ} (hk : 0 < k) (g : Fin k → ℝ) :
    (∃ t : Fin k → ℝ, ∑ i, t i = 0 ∧ ∀ i, 0 < g i + t i) ↔ 0 < ∑ i, g i := by
  haveI : Nonempty (Fin k) := ⟨⟨0, hk⟩⟩
  have hkR : (0:ℝ) < k := by exact_mod_cast hk
  constructor
  · rintro ⟨t, h0, h⟩
    have : 0 < ∑ i, (g i + t i) := Finset.sum_pos (fun i _ => h i) univ_nonempty
    rw [Finset.sum_add_distrib, h0, add_zero] at this; exact this
  · intro h
    refine ⟨fun i => (∑ j, g j) / k - g i, ?_, fun i => ?_⟩
    · rw [Finset.sum_sub_distrib]
      simp only [Finset.sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
      rw [mul_div_cancel₀ _ hkR.ne', sub_self]
    · have : 0 < (∑ j, g j) / k := div_pos h hkR
      linarith

/-- Interactions (Chapter 59): the only way to write outcomes as sums over subsets. -/
theorem interactions {A : Type} [DecidableEq A] (F m : Finset A → ℝ) :
    (∀ S, F S = ∑ T ∈ S.powerset, m T) →
      ∀ S, m S = ∑ U ∈ S.powerset, (-1 : ℝ) ^ U.card * F (S \ U) := by
  intro h S
  have e1 : ∀ U ∈ S.powerset, (-1 : ℝ) ^ U.card * F (S \ U)
      = ∑ R ∈ S.powerset, if U ⊆ S \ R then (-1 : ℝ) ^ U.card * m R else 0 := by
    intro U hU
    rw [Finset.mem_powerset] at hU
    rw [h (S \ U), Finset.mul_sum, ← Finset.sum_filter]
    apply Finset.sum_congr _ (fun _ _ => rfl)
    ext R
    simp only [Finset.mem_powerset, Finset.mem_filter, Finset.subset_sdiff]
    constructor
    · rintro ⟨h1, h2⟩; exact ⟨h1, hU, h2.symm⟩
    · rintro ⟨h1, _, h2⟩; exact ⟨h1, h2.symm⟩
  rw [Finset.sum_congr rfl e1, Finset.sum_comm]
  have e2 : ∀ R ∈ S.powerset, (∑ U ∈ S.powerset, if U ⊆ S \ R then (-1 : ℝ) ^ U.card * m R else 0)
      = if R = S then m S else 0 := by
    intro R hR
    rw [Finset.mem_powerset] at hR
    have e3 : (∑ U ∈ S.powerset, if U ⊆ S \ R then (-1 : ℝ) ^ U.card * m R else 0)
        = (∑ U ∈ (S \ R).powerset, (-1 : ℝ) ^ U.card) * m R := by
      rw [Finset.sum_mul, ← Finset.sum_filter]
      apply Finset.sum_congr _ (fun _ _ => rfl)
      ext U
      simp only [Finset.mem_powerset, Finset.mem_filter]
      exact ⟨fun h => h.2, fun h => ⟨h.trans Finset.sdiff_subset, h⟩⟩
    have e4 : (∑ U ∈ (S \ R).powerset, (-1 : ℝ) ^ U.card) = if S \ R = ∅ then 1 else 0 := by
      have := Finset.sum_powerset_neg_one_pow_card (x := S \ R)
      have h5 : ((∑ U ∈ (S \ R).powerset, (-1 : ℤ) ^ U.card : ℤ) : ℝ)
          = ((if S \ R = ∅ then 1 else 0 : ℤ) : ℝ) := by rw [this]
      push_cast at h5
      exact h5
    rw [e3, e4]
    by_cases hRS : R = S
    · subst hRS; simp
    · have : S \ R ≠ ∅ := fun h => hRS (Finset.Subset.antisymm hR (Finset.sdiff_eq_empty_iff_subset.1 h))
      rw [if_neg this, if_neg hRS, zero_mul]
  rw [Finset.sum_congr rfl e2]
  simp
end NWO31
#print axioms NWO31.service
#print axioms NWO31.rival
#print axioms NWO31.advantage
#print axioms NWO31.every_scale
#print axioms NWO31.limited_scales
#print axioms NWO31.private_answers
#print axioms NWO31.heap
#print axioms NWO31.adding
#print axioms NWO31.gini
#print axioms NWO31.no_sure_loss
#print axioms NWO31.boxes
#print axioms NWO31.friends
#print axioms NWO31.doubt
#print axioms NWO31.school
#print axioms NWO31.majority
#print axioms NWO31.vetoes
#print axioms NWO31.interactions
