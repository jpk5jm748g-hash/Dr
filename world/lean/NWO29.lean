/- Formal proofs: statements of Chapters 56 to 69. The numbers are those of the book. -/
import Mathlib
open Finset

namespace NWO29

/-- Final demand required by a value-added target (Chapter 56), with the case of equality. -/
theorem demand {n : ℕ} (μ : Fin n → ℝ) (M T : ℝ) (hM : 0 < M) (hμ : ∀ j, μ j ≤ M) :
    (∀ f : Fin n → ℝ, (∀ j, 0 ≤ f j) → T ≤ ∑ j, μ j * f j → T / M ≤ ∑ j, f j) ∧
    ((∃ j, μ j = M) → 0 ≤ T → ∃ f : Fin n → ℝ, (∀ j, 0 ≤ f j) ∧ ∑ j, μ j * f j = T ∧
      ∑ j, f j = T / M) := by
  constructor
  · intro f hf h
    rw [div_le_iff₀ hM, Finset.sum_mul]
    refine h.trans (Finset.sum_le_sum fun j _ => ?_)
    rw [mul_comm (f j) M]
    exact mul_le_mul_of_nonneg_right (hμ j) (hf j)
  · rintro ⟨j, hj⟩ hT
    refine ⟨fun i => if i = j then T / M else 0, fun i => ?_, ?_, by simp⟩
    · show 0 ≤ (if i = j then T / M else 0)
      split_ifs
      · exact div_nonneg hT hM.le
      · exact le_rfl
    · simp only [mul_ite, mul_zero, Finset.sum_ite_eq', mem_univ, if_true, hj]
      field_simp

/-- What all holders of an asset gain together (Chapter 60). -/
theorem holders {J : Type} [Fintype J] (T : ℕ) (p d : ℕ → ℝ) (N f : J → ℕ → ℝ) :
    ∑ j, (p T * N j T - p 0 * N j 0
        + ∑ t ∈ range T, (d (t+1) * N j t - p (t+1) * (N j (t+1) - N j t) - f j (t+1)))
      = p T * ∑ j, N j T - p 0 * ∑ j, N j 0
        + ∑ t ∈ range T, (d (t+1) * ∑ j, N j t - p (t+1) * (∑ j, N j (t+1) - ∑ j, N j t)
          - ∑ j, f j (t+1)) := by
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_comm]
  congr 1
  apply Finset.sum_congr rfl
  intro t _
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_sub_distrib]

/-- Automatic exchanges (Chapter 61): on the curve xy = k the value px + y is at least 2√(pk), and
at the final price r p₀ this is the part 2√r/(1+r) of what the initial holdings are worth. -/
theorem pool (x0 p0 r : ℝ) (hx : 0 < x0) (hp : 0 < p0) (hr : 0 < r) :
    (∀ x y : ℝ, 0 < x → 0 < y → x * y = x0 * (p0 * x0) →
      2 * Real.sqrt (r * p0 * (x0 * (p0 * x0))) ≤ r * p0 * x + y) ∧
    2 * Real.sqrt (r * p0 * (x0 * (p0 * x0))) / (r * p0 * x0 + p0 * x0)
      = 2 * Real.sqrt r / (1 + r) ∧ 2 * Real.sqrt r / (1 + r) ≤ 1 := by
  refine ⟨?_, ?_, ?_⟩
  · intro x y hx' hy h
    have e : r * p0 * (x0 * (p0 * x0)) = (r * p0 * x) * y := by rw [← h]; ring
    have h1 : 0 ≤ r * p0 * x := by positivity
    rw [e, Real.sqrt_mul h1]
    nlinarith [sq_nonneg (Real.sqrt (r * p0 * x) - Real.sqrt y), Real.sq_sqrt h1, Real.sq_sqrt hy.le]
  · have e : r * p0 * (x0 * (p0 * x0)) = r * (p0 * x0) ^ 2 := by ring
    have h1 : 0 < p0 * x0 := mul_pos hp hx
    rw [e, Real.sqrt_mul hr.le, Real.sqrt_sq h1.le]
    have e2 : r * p0 * x0 + p0 * x0 = (1 + r) * (p0 * x0) := by ring
    rw [e2, ← mul_assoc]
    exact mul_div_mul_right _ _ h1.ne'
  · rw [div_le_one (by linarith)]
    nlinarith [sq_nonneg (Real.sqrt r - 1), Real.sq_sqrt hr.le]

/-- Growth without losers (Chapter 64). -/
theorem no_losers {n : ℕ} (hn : 0 < n) (T : ℕ) (b : ℕ → Fin n → ℝ) (a C : ℕ → ℝ)
    (hb : ∀ t i, a t ≤ b t i) (hC : ∀ t, C t ≤ n * a t) (i : Fin n) :
    (∀ t, 0 ≤ b t i - C t / n) ∧
      ∑ t ∈ range T, (a t - C t / n) ≤ ∑ t ∈ range T, (b t i - C t / n) := by
  have hnR : (0:ℝ) < n := by exact_mod_cast hn
  constructor
  · intro t
    have : C t / n ≤ a t := by rw [div_le_iff₀ hnR]; linarith [hC t]
    linarith [hb t i]
  · exact Finset.sum_le_sum fun t _ => by linarith [hb t i]

/-- A reserve for every sequence of losses (Chapter 65). -/
theorem reserve (M γ α : ℝ) (hM : 0 ≤ M) (hγ : 0 < γ) (h0 : 0 ≤ α) (h1 : α ≤ 1)
    (X b e : ℕ → ℝ) (hX : ∀ t, 0 ≤ X t ∧ X t ≤ M) (hb : 0 ≤ b 0 ∧ b 0 ≤ M)
    (he : ∀ t, e t = if b t < X t then 1 else 0) (hs : ∀ t, b (t+1) = b t + γ * (e t - α))
    (T : ℕ) (hT : 0 < T) :
    |(∑ t ∈ range T, e t) / T - α| ≤ (M + γ) / (γ * T) := by
  have g1 : 0 ≤ γ * α := mul_nonneg hγ.le h0
  have g2 : 0 ≤ γ * (1 - α) := mul_nonneg hγ.le (by linarith)
  have range_ : ∀ t, -(γ * α) ≤ b t ∧ b t ≤ M + γ * (1 - α) := by
    intro t
    induction t with
    | zero => exact ⟨by linarith [hb.1], by linarith [hb.2]⟩
    | succ m ih =>
      rw [hs m, he m]
      split_ifs with h
      · have := (hX m).2
        constructor <;> nlinarith [ih.1]
      · have := (hX m).1
        push_neg at h
        constructor <;> nlinarith [ih.2]
  have total : b T - b 0 = γ * (∑ t ∈ range T, e t - T * α) := by
    have h2 := Finset.sum_range_sub b T
    have h3 : ∀ t ∈ range T, b (t+1) - b t = γ * (e t - α) := fun t _ => by rw [hs t]; ring
    rw [Finset.sum_congr rfl h3, ← Finset.mul_sum, Finset.sum_sub_distrib] at h2
    simp only [Finset.sum_const, card_range, nsmul_eq_mul] at h2
    exact h2.symm
  have hTR : (0:ℝ) < T := by exact_mod_cast hT
  have e1 : (∑ t ∈ range T, e t) / T - α = (b T - b 0) / (γ * T) := by
    rw [total]; field_simp; ring
  rw [e1, abs_div, abs_of_pos (mul_pos hγ hTR)]
  apply div_le_div_of_nonneg_right _ (mul_pos hγ hTR).le
  have h4 := range_ T
  rw [abs_le]
  constructor <;> nlinarith [hb.1, hb.2, h4.1, h4.2]

/-- Sellers in a line, linear demand (Chapter 67): the best price of a seller who pays his customers
by the price r before him lies in the middle, and the average distance from cost is small. -/
theorem line (A B c : ℝ) (hB : 0 ≤ B) :
    (∀ r p : ℝ, (p - c) * (A - B * p) - (p - r) * (A - B * r)
      ≤ ((r + c) / 2 - c) * (A - B * ((r + c) / 2)) - ((r + c) / 2 - r) * (A - B * r)) ∧
    ∀ p : ℕ → ℝ, c ≤ p 0 → (∀ k, p (k+1) = (p k + c) / 2) →
      (∀ k, p k - c = (p 0 - c) / 2 ^ k) ∧
        ∀ N, ∑ k ∈ range N, (p (k+1) - c) ≤ p 0 - c := by
  constructor
  · intro r p
    nlinarith [mul_nonneg hB (sq_nonneg (p - (r + c) / 2))]
  · intro p h0 hp
    have h1 : ∀ k, p k - c = (p 0 - c) / 2 ^ k := by
      intro k
      induction k with
      | zero => simp
      | succ m ih =>
        rw [hp m, pow_succ, ← div_div, ← ih]; ring
    refine ⟨h1, fun N => ?_⟩
    have h2 : ∑ k ∈ range N, (p (k+1) - c) = (p 0 - c) - (p N - c) := by
      induction N with
      | zero => simp
      | succ m ih => rw [Finset.sum_range_succ, ih, hp m]; ring
    have h3 : 0 ≤ p N - c := by
      rw [h1]; exact div_nonneg (by linarith) (by positivity)
    linarith

/-- What a trial is worth (Chapter 67): the lower bound of its expected value is positive exactly
above the threshold. G stands for b qᵀ V₁ and L for α qᵀ M. -/
theorem trial (C G L π : ℝ) (h : 0 < G + L) :
    0 < π * G - (1 - π) * L - C ↔ (C + L) / (G + L) < π := by
  rw [div_lt_iff₀ h]
  constructor <;> intro h <;> linarith

/-- What the residual is (Chapter 67): growth accounting without a production function. -/
theorem residual (Y L K w R Y' L' K' w' R' : ℝ) (hY : 0 < Y) (hL : 0 < L) (hK : 0 < K) (hw : 0 < w)
    (hR : 0 < R) (e : Y = w * L + R * K) (e' : Y' = w' * L + w * L' + R' * K + R * K') :
    Y' / Y - (w * L / Y) * (L' / L) - (1 - w * L / Y) * (K' / K)
      = (w * L / Y) * (w' / w) + (1 - w * L / Y) * (R' / R) := by
  have h1 : 1 - w * L / Y = R * K / Y := by rw [e] at hY ⊢; field_simp
  rw [h1, e']
  field_simp
  ring

/-- There is no other rule (Chapter 68): demands (A) and (B) leave only the shares open. -/
theorem no_other_rule {n : ℕ} {X : Fin n → Type} (W : (∀ i, X i) → ℝ) (U : Fin n → (∀ i, X i) → ℝ)
    (A : ∀ i x z, U i (Function.update x i z) - U i x = W (Function.update x i z) - W x)
    (k : Fin n → ℝ)
    (B : ∀ i x, IsGreatest {u | ∃ z, u = U i (Function.update x i z)} (k i)) :
    ∀ i x, ∃ m, IsGreatest {u | ∃ z, u = W (Function.update x i z)} m ∧ U i x = k i - (m - W x) := by
  intro i x
  obtain ⟨⟨z, hz⟩, hk⟩ := B i x
  refine ⟨W (Function.update x i z), ⟨⟨z, rfl⟩, ?_⟩, ?_⟩
  · rintro u ⟨y, rfl⟩
    have h1 := hk ⟨y, rfl⟩
    have h2 := A i x z
    have h3 := A i x y
    linarith
  · have h2 := A i x z
    linarith

/-- Balance needs an order (Chapter 68), two agents: if payments of the rule add up to a constant,
the total is a sum of two functions of one choice each. -/
theorem balance {X Y : Type} (W : X → Y → ℝ) (m1 : Y → ℝ) (m2 : X → ℝ) (k : ℝ)
    (h : ∀ x y, (m1 y - W x y) + (m2 x - W x y) + W x y = k) :
    ∃ (f : X → ℝ) (g : Y → ℝ), ∀ x y, W x y = f x + g y :=
  ⟨fun x => m2 x - k, m1, fun x y => by have := h x y; simp only; linarith⟩

/-- Growing without the chance of ruin (Chapter 68), part (i). -/
theorem no_ruin (R g : ℕ → ℝ) (θ l : ℝ) (h0 : 0 < θ) (h1 : θ < 1) (hl : 0 < l) (hR : 0 < R 0)
    (hg : ∀ t, -l ≤ g t) (hs : ∀ t, R (t+1) = R t + θ * R t / l * g t) :
    ∀ t, (1 - θ) ^ t * R 0 ≤ R t ∧ 0 < R t ∧ R 0 - R t < R 0 := by
  have key : ∀ t, (1 - θ) ^ t * R 0 ≤ R t := by
    intro t
    induction t with
    | zero => simp
    | succ m ih =>
      have h2 : 0 < (1 - θ) ^ m * R 0 := mul_pos (pow_pos (by linarith) m) hR
      have h3 : 0 < R m := lt_of_lt_of_le h2 ih
      have h4 : -1 ≤ g m / l := by rw [le_div_iff₀ hl]; linarith [hg m]
      have h5 : R (m+1) = R m * (1 + θ * (g m / l)) := by rw [hs m]; ring
      have h6 : 1 - θ ≤ 1 + θ * (g m / l) := by nlinarith
      calc (1 - θ) ^ (m+1) * R 0 = (1 - θ) * ((1 - θ) ^ m * R 0) := by ring
        _ ≤ (1 - θ) * R m := mul_le_mul_of_nonneg_left ih (by linarith)
        _ ≤ (1 + θ * (g m / l)) * R m := mul_le_mul_of_nonneg_right h6 h3.le
        _ = R (m+1) := by rw [h5]; ring
  intro t
  have h2 : 0 < (1 - θ) ^ t * R 0 := mul_pos (pow_pos (by linarith) t) hR
  have h3 := key t
  exact ⟨h3, by linarith, by linarith⟩

/-- Compensation that costs something (Chapter 68). a i is the gain of i; each unit paid out needs
1 + χ units raised. -/
theorem office {n : ℕ} (a : Fin n → ℝ) (χ : ℝ) (hχ : 0 ≤ χ) :
    (∃ g r : Fin n → ℝ, (∀ i, 0 ≤ g i ∧ 0 ≤ r i ∧ 0 ≤ a i - g i + r i) ∧
      (1 + χ) * ∑ i, r i ≤ ∑ i, g i) ↔
    (1 + χ) * ∑ i, max (-a i) 0 ≤ ∑ i, max (a i) 0 := by
  have split : ∑ i, a i = ∑ i, max (a i) 0 - ∑ i, max (-a i) 0 := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rcases le_total 0 (a i) with h | h
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
  constructor
  · rintro ⟨g, r, h, hs⟩
    have h1 : ∑ i, max (-a i) 0 ≤ ∑ i, max (-a i) 0 := le_rfl
    have h2 : ∑ i, g i ≤ ∑ i, a i + ∑ i, r i := by
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun i _ => by linarith [(h i).2.2]
    have h3 : ∑ i, (g i - max (a i) 0) ≤ ∑ i, (r i - max (-a i) 0) := by
      apply Finset.sum_le_sum
      intro i _
      obtain ⟨p, q, s⟩ := h i
      rcases le_total 0 (a i) with h | h
      · rw [max_eq_left h, max_eq_right (by linarith)]; linarith
      · rw [max_eq_right h, max_eq_left (by linarith)]; linarith
    have h4 : ∑ i, max (-a i) 0 ≤ ∑ i, (r i + max (g i - max (a i) 0) 0) := by
      apply Finset.sum_le_sum
      intro i _
      obtain ⟨p, q, s⟩ := h i
      rcases le_total 0 (a i) with h | h
      · rw [max_eq_right (by linarith : -a i ≤ 0)]
        exact add_nonneg q (le_max_right _ _)
      · rw [max_eq_left (by linarith : 0 ≤ -a i), max_eq_right h]
        have := le_max_right (g i - 0) 0
        linarith
    -- receipts cover the losses
    have h5 : ∑ i, max (-a i) 0 ≤ ∑ i, r i := by
      apply Finset.sum_le_sum
      intro i _
      obtain ⟨p, q, s⟩ := h i
      exact max_le (by linarith) q
    nlinarith
  · intro h
    set L := ∑ i, max (-a i) 0 with hL
    set G := ∑ i, max (a i) 0 with hG
    have L0 : 0 ≤ L := Finset.sum_nonneg fun i _ => le_max_right _ _
    have G0 : 0 ≤ G := Finset.sum_nonneg fun i _ => le_max_right _ _
    rcases eq_or_lt_of_le G0 with h1 | h1
    · have h2 : L = 0 := by nlinarith
      refine ⟨fun _ => 0, fun _ => 0, fun i => ⟨le_rfl, le_rfl, ?_⟩, by simp⟩
      have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => le_max_right (-a i) 0)).1
        (hL.symm.trans h2) i (mem_univ i)
      have h3 := le_max_left (-a i) 0
      show 0 ≤ a i - 0 + 0
      linarith
    · let q : ℝ := (1 + χ) * L / G
      have q0 : 0 ≤ q := div_nonneg (mul_nonneg (by linarith) L0) G0
      have q1 : q ≤ 1 := (div_le_one h1).2 h
      refine ⟨fun i => max (a i) 0 * q, fun i => max (-a i) 0, fun i => ⟨?_, le_max_right _ _, ?_⟩, ?_⟩
      · exact mul_nonneg (le_max_right _ _) q0
      · show 0 ≤ a i - max (a i) 0 * q + max (-a i) 0
        rcases le_total 0 (a i) with h | h
        · rw [max_eq_left h, max_eq_right (by linarith : -a i ≤ 0)]; nlinarith
        · rw [max_eq_right h, max_eq_left (by linarith : 0 ≤ -a i)]; linarith
      · show (1 + χ) * L ≤ ∑ i, max (a i) 0 * q
        rw [← Finset.sum_mul, ← hG]
        have : G * q = (1 + χ) * L := by simp only [q]; field_simp
        linarith

/-- What a threat is worth without the rule (Chapter 68), part (i). -/
theorem threat (V u1 u2 c h : ℝ) :
    u1 + (V - u1 - u2) / 2 = (V + u1 - u2) / 2 ∧
      ((u1 - c) + (V - (u1 - c) - (u2 - h)) / 2) - (u1 + (V - u1 - u2) / 2) = (h - c) / 2 := by
  constructor <;> ring

/-- Joining spreads (Chapter 68): there is a largest group in which all want to stay, and nobody
outside wants to join it. -/
theorem joining {n : ℕ} (H : Fin n → Fin n → ℝ) (hH : ∀ i j, 0 ≤ H i j) (c : Fin n → ℝ) :
    ∃ S : Finset (Fin n), (∀ i ∈ S, c i ≤ ∑ j ∈ S, H i j) ∧
      (∀ S' : Finset (Fin n), (∀ i ∈ S', c i ≤ ∑ j ∈ S', H i j) → S' ⊆ S) ∧
      ∀ i, i ∉ S → ∑ j ∈ S, H i j < c i := by
  classical
  let G : Finset (Finset (Fin n)) := univ.filter (fun S => ∀ i ∈ S, c i ≤ ∑ j ∈ S, H i j)
  let S : Finset (Fin n) := G.biUnion id
  have big : ∀ S' : Finset (Fin n), (∀ i ∈ S', c i ≤ ∑ j ∈ S', H i j) → S' ⊆ S := by
    intro S' h
    exact Finset.subset_biUnion_of_mem id (by simp only [G, mem_filter, mem_univ, true_and]; exact h)
  have stay : ∀ i ∈ S, c i ≤ ∑ j ∈ S, H i j := by
    intro i hi
    obtain ⟨S', hS', hi'⟩ := Finset.mem_biUnion.1 hi
    have h1 := (mem_filter.1 hS').2
    exact (h1 i hi').trans
      (Finset.sum_le_sum_of_subset_of_nonneg (big S' h1) fun j _ _ => hH i j)
  refine ⟨S, stay, big, fun i hi => ?_⟩
  by_contra hcon
  push_neg at hcon
  have h2 : insert i S ⊆ S := by
    apply big
    intro k hk
    have h3 : ∑ j ∈ S, H k j ≤ ∑ j ∈ insert i S, H k j :=
      Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_insert _ _) fun j _ _ => hH k j
    rcases Finset.mem_insert.1 hk with rfl | hk
    · exact hcon.trans h3
    · exact (stay k hk).trans h3
  exact hi (h2 (Finset.mem_insert_self i S))

/-- What data are worth (Chapter 68), part (i): if later data add less, paying everybody what he adds
costs at most the whole worth; if they add more, at least the whole worth. -/
theorem data {n : ℕ} (v : Finset (Fin n) → ℝ) (v0 : v ∅ = 0) :
    ((∀ S T : Finset (Fin n), ∀ i, S ⊆ T → i ∉ T → v (insert i T) - v T ≤ v (insert i S) - v S) →
      ∑ i, (v univ - v (univ.erase i)) ≤ v univ) ∧
    ((∀ S T : Finset (Fin n), ∀ i, S ⊆ T → i ∉ T → v (insert i S) - v S ≤ v (insert i T) - v T) →
      v univ ≤ ∑ i, (v univ - v (univ.erase i))) := by
  classical
  have last : ∀ i, v univ = v (insert i (univ.erase i)) := by
    intro i; rw [Finset.insert_erase (mem_univ i)]
  constructor
  · intro h
    have : ∀ S : Finset (Fin n), ∑ i ∈ S, (v univ - v (univ.erase i)) ≤ v S := by
      intro S
      induction S using Finset.induction_on with
      | empty => simp [v0]
      | insert hi ih =>
        rename_i i S
        rw [Finset.sum_insert hi]
        have h1 := h S (univ.erase i) i
          (fun x hx => Finset.mem_erase.2 ⟨fun e => hi (e ▸ hx), mem_univ x⟩) (Finset.not_mem_erase i _)
        rw [← last i] at h1
        linarith
    exact this univ
  · intro h
    have : ∀ S : Finset (Fin n), v S ≤ ∑ i ∈ S, (v univ - v (univ.erase i)) := by
      intro S
      induction S using Finset.induction_on with
      | empty => simp [v0]
      | insert hi ih =>
        rename_i i S
        rw [Finset.sum_insert hi]
        have h1 := h S (univ.erase i) i
          (fun x hx => Finset.mem_erase.2 ⟨fun e => hi (e ▸ hx), mem_univ x⟩) (Finset.not_mem_erase i _)
        rw [← last i] at h1
        linarith
    exact this univ

/-- How long a tariff war must last (Chapter 68), one departure: f under free trade, w in the war,
G the gain of one round; the war lasts T rounds. -/
theorem tariff_war (f w G δ : ℝ) (T : ℕ) :
    f + G + ∑ r ∈ range T, δ ^ (r+1) * w ≤ f + ∑ r ∈ range T, δ ^ (r+1) * f ↔
      G ≤ (f - w) * ∑ r ∈ range T, δ ^ (r+1) := by
  rw [← Finset.sum_mul, ← Finset.sum_mul]
  constructor <;> intro h <;> linarith

/-- The list of powers (Chapter 69): the world should do task k exactly if s k > u k. -/
theorem powers {n : ℕ} (s u : Fin n → ℝ) :
    (∀ S : Finset (Fin n), ∑ k ∈ S, (s k - u k) ≤ ∑ k, max 0 (s k - u k)) ∧
    ∑ k ∈ univ.filter (fun k => u k < s k), (s k - u k) = ∑ k, max 0 (s k - u k) ∧
    ∑ k, max 0 (s k - u k) - ∑ k, (s k - u k) = ∑ k, max 0 (u k - s k) := by
  refine ⟨fun S => ?_, ?_, ?_⟩
  · exact (Finset.sum_le_sum fun k _ => le_max_right 0 (s k - u k)).trans
      (Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ S) fun k _ _ => le_max_left _ _)
  · rw [Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro k _
    split_ifs with h
    · rw [max_eq_right (by linarith)]
    · rw [max_eq_left (by linarith [not_lt.1 h])]
  · rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro k _
    rcases le_total (u k) (s k) with h | h
    · rw [max_eq_right (by linarith), max_eq_left (by linarith)]; ring
    · rw [max_eq_left (by linarith), max_eq_right (by linarith)]; ring

/-- Too few sources (Chapter 69): the number that is best for the buyer is never above one that
society would prefer. -/
theorem sources (Q : ℕ → ℝ) (hQ : Antitone Q) (c l L : ℝ) (hl : l ≤ L) (m : ℕ)
    (best : ∀ m', c * m + l * Q m ≤ c * m' + l * Q m') :
    ∀ m', m' < m → c * m + L * Q m ≤ c * m' + L * Q m' := by
  intro m' h
  have h1 := best m'
  have h2 := hQ h.le
  nlinarith

/-- Claims with a deposit (Chapter 69), part (i). -/
theorem deposit (g v r e : ℝ) (hr : 0 < r) (he : 0 < e) :
    (∃ f, g ≤ r * f ∧ e * f ≤ v) ↔ g * e ≤ v * r := by
  constructor
  · rintro ⟨f, h1, h2⟩
    nlinarith [mul_le_mul_of_nonneg_right h1 he.le, mul_le_mul_of_nonneg_right h2 hr.le]
  · intro h
    refine ⟨g / r, by rw [mul_div_cancel₀ g hr.ne'], ?_⟩
    rw [mul_div_assoc', div_le_iff₀ hr]; linarith

/-- A price for freedom that both sides keep (Chapter 69). -/
theorem freedom (h b δ : ℝ) (hδ : δ < 1) :
    (∃ e, h ≤ e ∧ b ≤ (b - e) / (1 - δ)) ↔ h ≤ δ * b := by
  have hp : 0 < 1 - δ := by linarith
  constructor
  · rintro ⟨e, h1, h2⟩
    rw [le_div_iff₀ hp] at h2; linarith
  · intro h1
    exact ⟨h, le_rfl, by rw [le_div_iff₀ hp]; linarith⟩

/-- Sharing a river (Chapter 69): V k is what the countries 1 to k can make, and w i j what the
neighbors i+1 to j can make alone. -/
theorem river (V : ℕ → ℝ) (V0 : V 0 = 0) (w : ℕ → ℕ → ℝ)
    (h : ∀ i j, i ≤ j → V i + w i j ≤ V j) (n : ℕ) :
    ∑ k ∈ range n, (V (k+1) - V k) = V n ∧
      ∀ i j, i ≤ j → w i j ≤ ∑ k ∈ Finset.Ico i j, (V (k+1) - V k) := by
  constructor
  · rw [Finset.sum_range_sub, V0, sub_zero]
  · intro i j hij
    rw [Finset.sum_Ico_eq_sub _ hij, Finset.sum_range_sub, Finset.sum_range_sub]
    linarith [h i j hij]

/-- Justice and peace (Chapter 69), parts (i) and (ii). -/
theorem justice (P W p J : ℝ) (hp : 0 < p) : W ≤ P - p * J ↔ J ≤ (P - W) / p := by
  rw [le_div_iff₀ hp]
  constructor <;> intro h <;> linarith

/-- A common guarantee and equal disarmament (Chapter 69): no member can win exactly if none has
half of all strength, and an equal factor changes nothing. -/
theorem guarantee {n : ℕ} (a : Fin n → ℝ) (i : Fin n) (θ : ℝ) (hθ : 0 < θ) :
    (a i < ∑ j ∈ univ.erase i, a j ↔ a i < (∑ j, a j) / 2) ∧
    (θ * a i < ∑ j ∈ univ.erase i, θ * a j ↔ a i < ∑ j ∈ univ.erase i, a j) := by
  have h := Finset.add_sum_erase univ a (mem_univ i)
  constructor
  · constructor <;> intro h1 <;> linarith
  · rw [← Finset.mul_sum]
    exact mul_lt_mul_left hθ
end NWO29
#print axioms NWO29.demand
#print axioms NWO29.holders
#print axioms NWO29.pool
#print axioms NWO29.no_losers
#print axioms NWO29.reserve
#print axioms NWO29.line
#print axioms NWO29.trial
#print axioms NWO29.residual
#print axioms NWO29.no_other_rule
#print axioms NWO29.balance
#print axioms NWO29.no_ruin
#print axioms NWO29.office
#print axioms NWO29.threat
#print axioms NWO29.joining
#print axioms NWO29.data
#print axioms NWO29.tariff_war
#print axioms NWO29.powers
#print axioms NWO29.sources
#print axioms NWO29.deposit
#print axioms NWO29.freedom
#print axioms NWO29.river
#print axioms NWO29.justice
#print axioms NWO29.guarantee
