/- Formal proofs of statements in "New World Order (NWO)".
   Numbers in the comments are those of the book, edition of 30 December 2026. -/
import Mathlib
open Finset

namespace NWO

/-- 68.1(i) The ledger: along a path the total falls by social costs and moves by luck. -/
theorem ledger (V s l : ℕ → ℝ) (n : ℕ) (h : ∀ k, k < n → V (k+1) = V k - s k + l k) :
    V 0 - V n = ∑ k ∈ range n, s k - ∑ k ∈ range n, l k := by
  induction n with
  | zero => simp
  | succ m ih =>
    have h1 := ih (fun k hk => h k (Nat.lt_succ_of_lt hk))
    have h2 := h m (Nat.lt_succ_self m)
    rw [sum_range_succ, sum_range_succ]
    linarith

/-- 67.46(i) Truth is strictly best in the tender, for every chance q of winning. -/
theorem tender (ρ : ℝ → ℝ) (Λ η q r c : ℝ) (hq0 : 0 ≤ q) (hq1 : q ≤ 1)
    (hρ : ∀ x y, ρ x - ρ y ≤ Λ * |x - y|) :
    q * (r - c) + ρ r - (1 + Λ + η) * |r - c| ≤ ρ c - η * |r - c| := by
  have h1 : r - c ≤ |r - c| := le_abs_self _
  have h0 : 0 ≤ |r - c| := abs_nonneg _
  have h2 : q * (r - c) ≤ |r - c| := by
    have a1 : q * (r - c) ≤ q * |r - c| := mul_le_mul_of_nonneg_left h1 hq0
    have a2 : q * |r - c| ≤ 1 * |r - c| := mul_le_mul_of_nonneg_right hq1 h0
    linarith
  have h3 := hρ r c
  have h4 : (1 + Λ + η) * |r - c| = |r - c| + Λ * |r - c| + η * |r - c| := by ring
  linarith

/-- 69.75(iii) Answers below the blow die out, and all blows together stay below x/(1-s). -/
theorem revenge (b : ℕ → ℝ) (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s < 1) (h : ∀ n, b (n+1) ≤ s * b n) :
    ∀ n, b n ≤ s ^ n * b 0 ∧ (1 - s) * ∑ k ∈ range n, b k ≤ b 0 * (1 - s ^ n) := by
  intro n
  induction n with
  | zero => simp
  | succ m ih =>
    obtain ⟨i1, i2⟩ := ih
    have h1 : b (m+1) ≤ s ^ (m+1) * b 0 := by
      have := mul_le_mul_of_nonneg_left i1 hs0
      calc b (m+1) ≤ s * b m := h m
        _ ≤ s * (s ^ m * b 0) := this
        _ = s ^ (m+1) * b 0 := by ring
    refine ⟨h1, ?_⟩
    rw [sum_range_succ]
    have h2 : (1 - s) * b m ≤ (1 - s) * (s ^ m * b 0) :=
      mul_le_mul_of_nonneg_left i1 (by linarith)
    have h3 : b 0 * (1 - s ^ (m+1)) = b 0 * (1 - s ^ m) + (1 - s) * (s ^ m * b 0) := by ring
    rw [h3, mul_add]
    linarith

/-- 70.77(i) One sum on one bill. -/
theorem one_sum (v : ℝ → ℝ) (hv : StrictMono v) (h0 : v 0 = 0) (x : ℝ) : 0 ≤ v x ↔ 0 ≤ x := by
  have h := hv.le_iff_le (a := 0) (b := x)
  rwa [h0] at h

/-- 70.78(i) Today or tomorrow: the number of days does not matter. -/
theorem put_off (c b β T : ℝ) :
    β * (-c + b * (T - 1)) ≤ -c + β * b * T ↔ c * (1 - β) ≤ β * b := by
  constructor <;> intro h <;> nlinarith

/-- 70.87(i) Who is weakened by care gives no more of it than is best for both. -/
theorem care (Y D : ℝ → ℝ) (hD : StrictAnti D) (a s : ℝ) (hs : ∀ x, Y x ≤ Y s)
    (ha : ∀ x, Y x + D x ≤ Y a + D a) : a ≤ s := by
  by_contra hc
  push_neg at hc
  have h1 := hD hc
  have h2 := hs a
  have h3 := ha s
  linarith

/-- 70.88(i) Pay that all colleagues see. -/
theorem pay_seen (N v a w : ℝ) (hN : 0 < N) :
    (N - 1) * (v - w) ≤ N * (v - a) ↔ a ≤ w + (v - w) / N := by
  rw [← sub_le_iff_le_add', le_div_iff₀ hN]
  constructor <;> intro h <;> nlinarith

/-- 74.2(i) Rules about one number: pairs are enough. -/
theorem pairs {n : ℕ} (hn : 0 < n) (C : Fin n → Set ℝ) (hC : ∀ i, (C i).OrdConnected)
    (h : ∀ i j, (C i ∩ C j).Nonempty) : ∃ x, ∀ i, x ∈ C i := by
  choose p hp using h
  have hl : ∀ i, ∃ k, ∀ j, p i k ≤ p i j := by
    intro i
    obtain ⟨k, _, hk⟩ := exists_min_image univ (p i) ⟨i, mem_univ i⟩
    exact ⟨k, fun j => hk j (mem_univ j)⟩
  choose k hk using hl
  obtain ⟨m, _, hm⟩ := exists_max_image univ (fun i => p i (k i)) ⟨⟨0, hn⟩, mem_univ _⟩
  exact ⟨p m (k m), fun j => (hC j).out (hp j (k j)).1 (hp m j).2 ⟨hm j (mem_univ j), hk m j⟩⟩

/-- 74.3(i) The step on which the undecidability rests: no procedure in the list decides
    exactly those cases n that procedure number n does not decide. -/
theorem diagonal (R : ℕ → ℕ → Prop) : ¬ ∃ d, ∀ n, R d n ↔ ¬ R n n := by
  rintro ⟨d, h⟩
  have := h d
  tauto

/-- 74.5(iii) For every reaction f, continuous or not, a forecast by lot is right on average. -/
theorem forecast (f : ℝ → ℝ) (hf : ∀ x, 0 ≤ x → x ≤ 1 → 0 ≤ f x ∧ f x ≤ 1) (η : ℝ) (hη : 0 < η) :
    ∃ x y p : ℝ, 0 ≤ x ∧ x ≤ 1 ∧ 0 ≤ y ∧ y ≤ 1 ∧ |x - y| ≤ η ∧ 0 ≤ p ∧ p ≤ 1 ∧
      p * f x + (1 - p) * f y = p * x + (1 - p) * y := by
  obtain ⟨N, hN⟩ := exists_nat_gt (1 / η)
  have hN0 : (0:ℝ) < N := lt_trans (by positivity) hN
  have hNn : 0 < N := by exact_mod_cast hN0
  have key : ∃ k : ℕ, k < N ∧ 0 ≤ f ((k:ℝ) / N) - (k:ℝ) / N ∧
      f (((k:ℝ) + 1) / N) - ((k:ℝ) + 1) / N ≤ 0 := by
    by_contra hcon
    push_neg at hcon
    have hall : ∀ k : ℕ, k ≤ N → 0 ≤ f ((k:ℝ) / N) - (k:ℝ) / N := by
      intro k
      induction k with
      | zero =>
        intro _
        have := (hf 0 le_rfl zero_le_one).1
        simpa using this
      | succ m ih =>
        intro hm
        have := hcon m (by omega) (ih (by omega))
        push_cast
        linarith
    obtain ⟨m, rfl⟩ : ∃ m, N = m + 1 := ⟨N - 1, by omega⟩
    have h1 := hcon m (by omega) (hall m (by omega))
    have h2 : ((m:ℝ) + 1) / ((m + 1 : ℕ) : ℝ) = 1 := by
      push_cast
      exact div_self (by positivity)
    rw [h2] at h1
    have := (hf 1 zero_le_one le_rfl).2
    linarith
  obtain ⟨k, hk, h1, h2⟩ := key
  have hk1 : ((k:ℝ) + 1) ≤ N := by exact_mod_cast hk
  have hk0 : (0:ℝ) ≤ k := Nat.cast_nonneg k
  have hd : |(k:ℝ) / N - ((k:ℝ) + 1) / N| ≤ η := by
    have e : (k:ℝ) / N - ((k:ℝ) + 1) / N = -(1 / N) := by ring
    rw [e, abs_neg, abs_of_pos (by positivity)]
    rw [div_le_iff₀ hN0]
    rw [div_lt_iff₀ hη] at hN
    linarith
  have b1 : (k:ℝ) / N ≤ 1 := by rw [div_le_one hN0]; linarith
  have b2 : ((k:ℝ) + 1) / N ≤ 1 := by rw [div_le_one hN0]; linarith
  have b3 : 0 ≤ (k:ℝ) / N := by positivity
  have b4 : 0 ≤ ((k:ℝ) + 1) / N := by positivity
  generalize (k:ℝ) / N = x at *
  generalize ((k:ℝ) + 1) / N = y at *
  by_cases hz : f x - x = 0
  · exact ⟨x, y, 1, b3, b1, b4, b2, hd, zero_le_one, le_rfl, by linarith⟩
  · have hpos : 0 < (f x - x) - (f y - y) := by
      have : 0 < f x - x := lt_of_le_of_ne h1 (Ne.symm hz)
      linarith
    refine ⟨x, y, -(f y - y) / ((f x - x) - (f y - y)), b3, b1, b4, b2, hd,
      div_nonneg (by linarith) hpos.le, ?_, ?_⟩
    · rw [div_le_one hpos]; linarith
    · have hne := hpos.ne'
      field_simp
      ring

/-- 74.7(i) Messages that may get lost: k is the number of messages that have arrived.
    One of the two, the sender of the last one, cannot tell k+1 from k. -/
theorem lost_messages (a b : ℕ → Bool) (same : ∀ k, a k = b k)
    (blind : ∀ k, a (k+1) = a k ∨ b (k+1) = b k) : ∀ k, a k = a 0 ∧ b k = b 0 := by
  intro k
  induction k with
  | zero => exact ⟨rfl, rfl⟩
  | succ m ih =>
    have h1 := same (m+1)
    have h2 := same m
    rcases blind m with h | h
    · exact ⟨h.trans ih.1, by rw [← h1, h, h2]; exact ih.2⟩
    · exact ⟨by rw [h1, h, ← h2]; exact ih.1, h.trans ih.2⟩

/-- 74.8 Judges: the family of winning sets belongs to one person. -/
theorem judges {n : ℕ} (W : Finset (Fin n) → Prop) (hN : W univ) (h0 : ¬ W ∅)
    (hc : ∀ C, W C ∨ W Cᶜ) (hi : ∀ C D, W C → W D → W (C ∩ D)) :
    ∃ d, ∀ C, W C ↔ d ∈ C := by
  classical
  have hall : ∀ T : Finset (Finset (Fin n)), (∀ C ∈ T, W C) → W (T.inf id) := by
    intro T
    refine Finset.induction_on T ?_ ?_
    · intro _
      simpa [Finset.inf_empty] using hN
    · intro A T' _ ih h
      rw [Finset.inf_insert]
      exact hi _ _ (h A (mem_insert_self _ _)) (ih fun C hC => h C (mem_insert_of_mem hC))
  let F : Finset (Finset (Fin n)) := univ.filter W
  have hS : W (F.inf id) := hall F (fun C hC => (mem_filter.mp hC).2)
  have hsub : ∀ C, W C → F.inf id ⊆ C := fun C hC =>
    Finset.inf_le (f := id) (mem_filter.mpr ⟨mem_univ C, hC⟩)
  have hne : (F.inf id).Nonempty := by
    rw [Finset.nonempty_iff_ne_empty]
    intro he
    rw [he] at hS
    exact h0 hS
  obtain ⟨d, hd⟩ := hne
  refine ⟨d, fun C => ⟨fun hC => hsub C hC hd, fun hC => ?_⟩⟩
  rcases hc C with h | h
  · exact h
  · exact absurd hC (mem_compl.mp (hsub _ h hd))

/-- 74.11 / 75.7(i) No answer that is told to a person who does the opposite is right. -/
theorem told : ¬ ∃ p : Bool, p = !p := by decide

/-- 75.1(i) Nobody loses if and only if every positive weighting of persons approves. -/
theorem common_ground {n : ℕ} (g : Fin n → ℝ) :
    (∀ i, 0 ≤ g i) ↔ ∀ w : Fin n → ℝ, (∀ i, 0 < w i) → 0 ≤ ∑ i, w i * g i := by
  constructor
  · intro h w hw
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hw i).le (h i)
  · intro h
    by_contra hc
    push_neg at hc
    obtain ⟨k, hk⟩ := hc
    have hS0 : 0 ≤ ∑ i, |g i| := Finset.sum_nonneg fun i _ => abs_nonneg _
    have hneg : 0 < -(g k) := by linarith
    have hM : 0 ≤ (∑ i, |g i| + 1) / (-(g k)) := div_nonneg (by linarith) hneg.le
    have h1 := h (fun i => 1 + if i = k then (∑ i, |g i| + 1) / (-(g k)) else 0) (by
      intro i
      by_cases hik : i = k
      · simp only [hik, if_true]; linarith
      · simp only [hik, if_false]; norm_num)
    have h2 : ∑ i, (1 + if i = k then (∑ i, |g i| + 1) / (-(g k)) else 0) * g i
        = ∑ i, g i + (∑ i, |g i| + 1) / (-(g k)) * g k := by
      simp only [add_mul, one_mul, ite_mul, zero_mul, Finset.sum_add_distrib,
        Finset.sum_ite_eq', mem_univ, if_true]
    have h3 : (∑ i, |g i| + 1) / (-(g k)) * g k = -(∑ i, |g i| + 1) := by
      rw [div_mul_eq_mul_div, div_eq_iff hneg.ne']
      ring
    have h4 : ∑ i, g i ≤ ∑ i, |g i| := Finset.sum_le_sum fun i _ => le_abs_self _
    rw [h2, h3] at h1
    linarith

/-- 75.8(i) The golden rule: the social cost of a choice of somebody who cares with weight a. -/
theorem golden (P X P' X' a : ℝ) (h : P' + a * X' ≤ P + a * X) :
    (P' + X') - (P + X) ≤ (1 - a) * (X' - X) := by nlinarith

/-- 75.13(ii) Witnesses who may all err together: q is the chance that all confirm a falsehood. -/
theorem witnesses (π r q p : ℝ) (h0 : 0 < π) (h1 : π < 1) (hr : 0 < r) (hq : r ≤ q)
    (hp1 : p ≤ 1) : π * p / ((1 - π) * q) ≤ π / ((1 - π) * r) := by
  have hq0 : 0 < q := lt_of_lt_of_le hr hq
  have h2 : 0 < 1 - π := by linarith
  rw [div_le_div_iff (mul_pos h2 hq0) (mul_pos h2 hr)]
  have h3 : p * r ≤ q := by nlinarith
  have h4 := mul_le_mul_of_nonneg_left h3 (mul_pos h0 h2).le
  nlinarith

/-- 76.12(ii) Equal parts treated: the totals differ by the mean of the differences. -/
theorem simpson {n : ℕ} (w s u : Fin n → ℝ) (h : ∀ i, 0 ≤ w i) (hs : ∀ i, u i ≤ s i) :
    ∑ i, w i * u i ≤ ∑ i, w i * s i :=
  Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hs i) (h i)

/-- 76.10(i) Alike or mixed, four people. -/
theorem alike (f : ℝ → ℝ → ℝ) (sym : ∀ x y, f x y = f y x)
    (h : ∀ a a' b b', a ≤ a' → b ≤ b' → f a' b + f a b' ≤ f a' b' + f a b)
    (a b c d : ℝ) (hab : a ≤ b) (hbc : b ≤ c) (hcd : c ≤ d) :
    f a c + f b d ≤ f a b + f c d ∧ f a d + f b c ≤ f a c + f b d := by
  have h1 := h a d b c (hab.trans (hbc.trans hcd)) hbc
  have h2 := h a b c d hab hcd
  rw [sym d b, sym d c] at h1
  constructor <;> linarith

end NWO

#print axioms NWO.ledger
#print axioms NWO.tender
#print axioms NWO.revenge
#print axioms NWO.one_sum
#print axioms NWO.put_off
#print axioms NWO.care
#print axioms NWO.pay_seen
#print axioms NWO.pairs
#print axioms NWO.diagonal
#print axioms NWO.forecast
#print axioms NWO.lost_messages
#print axioms NWO.judges
#print axioms NWO.told
#print axioms NWO.common_ground
#print axioms NWO.golden
#print axioms NWO.witnesses
#print axioms NWO.simpson
#print axioms NWO.alike
