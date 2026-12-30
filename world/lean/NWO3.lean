/- Formal proofs, third part: Theorem 1.1 of the book in full, and statements of Chapters 74 to 78. -/
import Mathlib
open Finset

namespace NWO

section cut
variable {n : ℕ}

/-- What account i receives less what it pays. -/
noncomputable def net (f : Fin n → Fin n → ℝ) (i : Fin n) : ℝ := ∑ j, (f j i - f i j)

/-- The capacity of all links that lead into A from outside. -/
noncomputable def capIn (c : Fin n → Fin n → ℝ) (A : Finset (Fin n)) : ℝ :=
  ∑ i ∈ A, ∑ j ∈ univ.filter (fun j => j ∉ A), c j i

theorem net_sum (f : Fin n → Fin n → ℝ) (A : Finset (Fin n)) :
    ∑ i ∈ A, net f i = ∑ i ∈ A, ∑ j ∈ univ.filter (fun j => j ∉ A), (f j i - f i j) := by
  have h1 : ∑ i ∈ A, ∑ j ∈ A, (f j i - f i j) = 0 := by
    have : ∑ i ∈ A, ∑ j ∈ A, f j i = ∑ i ∈ A, ∑ j ∈ A, f i j := Finset.sum_comm
    simp only [Finset.sum_sub_distrib]; linarith
  have h2 : ∀ i ∈ A, net f i = ∑ j ∈ A, (f j i - f i j)
      + ∑ j ∈ univ.filter (fun j => j ∉ A), (f j i - f i j) := by
    intro i _
    unfold net
    rw [← Finset.sum_filter_add_sum_filter_not univ (fun j => j ∈ A)]
    simp
  rw [Finset.sum_congr rfl h2, Finset.sum_add_distrib, h1, zero_add]

/-- The shortfall of account i. -/
noncomputable def sh (d : Fin n → ℝ) (f : Fin n → Fin n → ℝ) (i : Fin n) : ℝ :=
  max (d i - net f i) 0

/-- One payment changed by e. -/
noncomputable def bump (f : Fin n → Fin n → ℝ) (a b : Fin n) (e : ℝ) : Fin n → Fin n → ℝ :=
  fun x y => f x y + if x = a ∧ y = b then e else 0

theorem net_bump (f : Fin n → Fin n → ℝ) (a b : Fin n) (e : ℝ) (i : Fin n) :
    net (bump f a b e) i = net f i + (if i = b then e else 0) - (if i = a then e else 0) := by
  unfold net bump
  have h1 : ∑ j, (if j = a ∧ i = b then e else 0) = if i = b then e else 0 := by
    by_cases h : i = b <;> simp [h]
  have h2 : ∑ j, (if i = a ∧ j = b then e else 0) = if i = a then e else 0 := by
    by_cases h : i = a <;> simp [h]
  have : ∀ j, (f j i + (if j = a ∧ i = b then e else 0)) - (f i j + (if i = a ∧ j = b then e else 0))
      = (f j i - f i j) + ((if j = a ∧ i = b then e else 0) - (if i = a ∧ j = b then e else 0)) := by
    intro j; ring
  simp only [this, Finset.sum_add_distrib, Finset.sum_sub_distrib, h1, h2]
  ring

/-- Moving a little money towards the larger shortfall lowers the sum of squares. -/
theorem bump_lower (d : Fin n → ℝ) (f : Fin n → Fin n → ℝ) (a b : Fin n) (e : ℝ)
    (he : 0 < e) (hlt : e < sh d f b - sh d f a) :
    ∑ i, (sh d (bump f a b e) i)^2 < ∑ i, (sh d f i)^2 := by
  have hab : a ≠ b := by rintro rfl; linarith
  have ha0 : 0 ≤ sh d f a := le_max_right _ _
  have hb : sh d f b = d b - net f b := by
    unfold sh
    apply max_eq_left
    by_contra h
    push_neg at h
    have : sh d f b = 0 := max_eq_right h.le
    linarith
  have hb' : sh d (bump f a b e) b = sh d f b - e := by
    have : net (bump f a b e) b = net f b + e := by
      rw [net_bump]; simp [hab.symm]
    unfold sh at *
    rw [this, max_eq_left]
    · rw [hb]; ring
    · rw [hb] at hlt; linarith [le_max_right (d a - net f a) 0]
  have ha' : sh d (bump f a b e) a ≤ sh d f a + e := by
    have : net (bump f a b e) a = net f a - e := by
      rw [net_bump]; simp [hab]
    unfold sh
    rw [this]
    apply max_le
    · linarith [le_max_left (d a - net f a) 0]
    · linarith [le_max_right (d a - net f a) 0]
  have ha'0 : 0 ≤ sh d (bump f a b e) a := le_max_right _ _
  have ho : ∀ i, i ≠ a → i ≠ b → sh d (bump f a b e) i = sh d f i := by
    intro i h1 h2
    unfold sh; rw [net_bump]; simp [h1, h2]
  have split : ∀ g : Fin n → ℝ, ∑ i, g i = g a + g b + ∑ i ∈ (univ.erase a).erase b, g i := by
    intro g
    rw [← Finset.add_sum_erase univ g (mem_univ a),
      ← Finset.add_sum_erase (univ.erase a) g (mem_erase.mpr ⟨hab.symm, mem_univ b⟩)]
    ring
  rw [split, split (fun i => (sh d f i)^2)]
  have hr : ∑ i ∈ (univ.erase a).erase b, (sh d (bump f a b e) i)^2
      = ∑ i ∈ (univ.erase a).erase b, (sh d f i)^2 := by
    apply Finset.sum_congr rfl
    intro i hi
    simp only [mem_erase] at hi
    rw [ho i hi.2.1 hi.1]
  rw [hr, hb']
  nlinarith

theorem continuous_net (i : Fin n) : Continuous (fun f : Fin n → Fin n → ℝ => net f i) := by
  unfold net; fun_prop

/-- Payments within the capacities that give every account at least d exist
    if and only if no group needs more than what can flow into it. -/
theorem payments_iff (c : Fin n → Fin n → ℝ) (hc : ∀ i j, 0 ≤ c i j) (d : Fin n → ℝ) :
    (∃ f : Fin n → Fin n → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧ ∀ i, d i ≤ net f i)
      ↔ ∀ A : Finset (Fin n), ∑ i ∈ A, d i ≤ capIn c A := by
  constructor
  · rintro ⟨f, hf, hd⟩ A
    calc ∑ i ∈ A, d i ≤ ∑ i ∈ A, net f i := Finset.sum_le_sum (fun i _ => hd i)
      _ = _ := net_sum f A
      _ ≤ capIn c A := by
        unfold capIn
        apply Finset.sum_le_sum; intro i _
        apply Finset.sum_le_sum; intro j _
        linarith [(hf j i).2, (hf i j).1]
  · intro h
    let K : Set (Fin n → Fin n → ℝ) := Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
    have hK : IsCompact K := isCompact_univ_pi (fun i => isCompact_univ_pi (fun j => isCompact_Icc))
    have hne : K.Nonempty := ⟨fun _ _ => 0, by
      intro i _ j _; exact ⟨le_refl _, hc i j⟩⟩
    have hcont : Continuous (fun f : Fin n → Fin n → ℝ => ∑ i, (sh d f i)^2) := by
      apply continuous_finset_sum; intro i _
      unfold sh
      exact ((continuous_const.sub (continuous_net i)).max continuous_const).pow 2
    obtain ⟨f, hfK, hmin⟩ := hK.exists_isMinOn hne hcont.continuousOn
    have hf : ∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j := fun i j => hfK i trivial j trivial
    have hle : ∀ g ∈ K, ∑ i, (sh d f i)^2 ≤ ∑ i, (sh d g i)^2 := fun g hg => hmin hg
    -- a larger shortfall is already served in full
    have full : ∀ a b, sh d f a < sh d f b → f a b = c a b := by
      intro a b hab
      by_contra hne'
      have hlt : f a b < c a b := lt_of_le_of_ne (hf a b).2 hne'
      set e := min (c a b - f a b) ((sh d f b - sh d f a)/2) with he
      have e0 : 0 < e := lt_min (by linarith) (by linarith)
      have e1 : e ≤ c a b - f a b := min_le_left _ _
      have e2 : e ≤ (sh d f b - sh d f a)/2 := min_le_right _ _
      have := bump_lower d f a b e e0 (by linarith)
      have hin : bump f a b e ∈ K := by
        intro i _ j _
        by_cases hij : i = a ∧ j = b
        · obtain ⟨rfl, rfl⟩ := hij
          simp only [bump, and_self, if_true, Set.mem_Icc]
          constructor <;> linarith [(hf i j).1]
        · simp only [bump, hij, if_false, add_zero]; exact hf i j
      linarith [hle _ hin]
    -- and pays nothing to a smaller one
    have none' : ∀ a b, sh d f a < sh d f b → f b a = 0 := by
      intro a b hab
      by_contra hne'
      have hlt : 0 < f b a := lt_of_le_of_ne (hf b a).1 (Ne.symm hne')
      set e := min (f b a) ((sh d f b - sh d f a)/2) with he
      have e0 : 0 < e := lt_min hlt (by linarith)
      have e1 : e ≤ f b a := min_le_left _ _
      have e2 : e ≤ (sh d f b - sh d f a)/2 := min_le_right _ _
      have hba : a ≠ b := by rintro rfl; linarith
      have key := bump_lower d f a b e e0 (by linarith)
      have same : ∀ i, net (bump f b a (-e)) i = net (bump f a b e) i := by
        intro i; rw [net_bump, net_bump]
        split_ifs <;> ring
      have key2 : ∑ i, (sh d (bump f b a (-e)) i)^2 < ∑ i, (sh d f i)^2 := by
        have : ∀ i, sh d (bump f b a (-e)) i = sh d (bump f a b e) i := by
          intro i; unfold sh; rw [same i]
        simp only [this]; exact key
      have hin : bump f b a (-e) ∈ K := by
        intro i _ j _
        by_cases hij : i = b ∧ j = a
        · obtain ⟨rfl, rfl⟩ := hij
          simp only [bump, and_self, if_true, Set.mem_Icc]
          constructor <;> linarith [(hf i j).2]
        · simp only [bump, hij, if_false, add_zero]; exact hf i j
      linarith [hle _ hin]
    refine ⟨f, hf, ?_⟩
    by_contra hcon
    push_neg at hcon
    obtain ⟨k, hk⟩ := hcon
    let A : Finset (Fin n) := univ.filter (fun i => 0 < sh d f i)
    have hkA : k ∈ A := by
      simp only [A, mem_filter, mem_univ, true_and]
      exact lt_max_of_lt_left (by linarith)
    have hA : ∀ i ∈ A, d i = net f i + sh d f i := by
      intro i hi
      simp only [A, mem_filter, mem_univ, true_and] at hi
      have : 0 < d i - net f i := by
        by_contra h'; push_neg at h'
        have : sh d f i = 0 := max_eq_right h'
        linarith
      have : sh d f i = d i - net f i := max_eq_left this.le
      linarith
    have hcut : ∑ i ∈ A, net f i = capIn c A := by
      rw [net_sum]; unfold capIn
      apply Finset.sum_congr rfl; intro i hi
      apply Finset.sum_congr rfl; intro j hj
      simp only [A, mem_filter, mem_univ, true_and] at hi hj
      have hj0 : sh d f j = 0 := le_antisymm (not_lt.mp hj) (le_max_right _ _)
      have hlt : sh d f j < sh d f i := by rw [hj0]; exact hi
      rw [full j i hlt, none' j i hlt]; ring
    have hpos : 0 < ∑ i ∈ A, sh d f i := by
      apply Finset.sum_pos
      · intro i hi; simpa [A] using hi
      · exact ⟨k, hkA⟩
    have : ∑ i ∈ A, d i = capIn c A + ∑ i ∈ A, sh d f i := by
      rw [Finset.sum_congr rfl hA, Finset.sum_add_distrib, hcut]
    linarith [h A]

/-- A settlement that leaves every account at least the gain l and its cash requirement. -/
def Settles (c : Fin n → Fin n → ℝ) (g h : Fin n → ℝ) (l : ℝ) : Prop :=
  ∃ f : Fin n → Fin n → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧
    ∀ i, l ≤ g i + net f i ∧ 0 ≤ h i + net f i

/-- Theorem 1.1, the test for a given common gain. -/
theorem common_gain_iff (c : Fin n → Fin n → ℝ) (hc : ∀ i j, 0 ≤ c i j) (g h : Fin n → ℝ) (l : ℝ) :
    Settles c g h l ↔ ∀ A T : Finset (Fin n), T ⊆ A →
      l * T.card ≤ ∑ i ∈ T, g i + ∑ i ∈ A \ T, h i + capIn c A := by
  have e : Settles c g h l ↔ ∃ f : Fin n → Fin n → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧
      ∀ i, max (l - g i) (- h i) ≤ net f i := by
    unfold Settles
    constructor
    · rintro ⟨f, hf, h1⟩; exact ⟨f, hf, fun i => max_le (by linarith [(h1 i).1]) (by linarith [(h1 i).2])⟩
    · rintro ⟨f, hf, h1⟩
      exact ⟨f, hf, fun i => ⟨by linarith [le_trans (le_max_left _ _) (h1 i)],
        by linarith [le_trans (le_max_right _ _) (h1 i)]⟩⟩
  rw [e, payments_iff c hc]
  constructor
  · intro H A T hT
    have h1 := H A
    have h2 : ∑ i ∈ T, (l - g i) + ∑ i ∈ A \ T, (- h i) ≤ ∑ i ∈ A, max (l - g i) (- h i) := by
      rw [← Finset.sum_sdiff hT, add_comm]
      exact add_le_add (Finset.sum_le_sum fun i _ => le_max_right _ _)
        (Finset.sum_le_sum fun i _ => le_max_left _ _)
    simp only [Finset.sum_sub_distrib, Finset.sum_neg_distrib, Finset.sum_const, nsmul_eq_mul] at h2
    linarith
  · intro H A
    have h1 := H A (A.filter fun i => - h i ≤ l - g i) (Finset.filter_subset _ _)
    have h2 : ∑ i ∈ A, max (l - g i) (- h i) =
        ∑ i ∈ A.filter (fun i => - h i ≤ l - g i), (l - g i)
          + ∑ i ∈ A \ A.filter (fun i => - h i ≤ l - g i), (- h i) := by
      rw [← Finset.sum_sdiff (Finset.filter_subset (fun i => - h i ≤ l - g i) A), add_comm]
      congr 1
      · apply Finset.sum_congr rfl; intro i hi; exact max_eq_left (Finset.mem_filter.mp hi).2
      · apply Finset.sum_congr rfl; intro i hi
        simp only [Finset.mem_sdiff, Finset.mem_filter, not_and, not_le] at hi
        exact max_eq_right (hi.2 hi.1).le
    rw [h2]
    simp only [Finset.sum_sub_distrib, Finset.sum_neg_distrib, Finset.sum_const, nsmul_eq_mul]
    linarith

/-- Theorem 1.1: if the cash test passes, the largest common gain is the least cut quotient. -/
theorem largest_common_gain (hn : 0 < n) (c : Fin n → Fin n → ℝ) (hc : ∀ i j, 0 ≤ c i j)
    (g h : Fin n → ℝ) (cash : ∀ A : Finset (Fin n), 0 ≤ ∑ i ∈ A, h i + capIn c A) :
    ∃ l, IsGreatest {l | Settles c g h l} l ∧
      (∃ A T : Finset (Fin n), T ⊆ A ∧ T.Nonempty ∧
        l = (∑ i ∈ T, g i + ∑ i ∈ A \ T, h i + capIn c A) / T.card) ∧
      ∀ A T : Finset (Fin n), T ⊆ A → T.Nonempty →
        l ≤ (∑ i ∈ T, g i + ∑ i ∈ A \ T, h i + capIn c A) / T.card := by
  let P : Finset (Finset (Fin n) × Finset (Fin n)) :=
    univ.filter (fun p => p.2 ⊆ p.1 ∧ p.2.Nonempty)
  let q : Finset (Fin n) × Finset (Fin n) → ℝ := fun p =>
    (∑ i ∈ p.2, g i + ∑ i ∈ p.1 \ p.2, h i + capIn c p.1) / p.2.card
  have hP : P.Nonempty := ⟨(univ, univ), by
    simp only [P, mem_filter, mem_univ, true_and]
    exact ⟨Finset.Subset.refl _, ⟨⟨0, hn⟩, mem_univ _⟩⟩⟩
  obtain ⟨p, hp, hpm⟩ := Finset.exists_min_image P q hP
  simp only [P, mem_filter, mem_univ, true_and] at hp
  have low : ∀ A T : Finset (Fin n), T ⊆ A → T.Nonempty → q p ≤ q (A, T) := by
    intro A T h1 h2
    exact hpm (A, T) (by simp only [P, mem_filter, mem_univ, true_and]; exact ⟨h1, h2⟩)
  refine ⟨q p, ⟨?_, ?_⟩, ⟨p.1, p.2, hp.1, hp.2, rfl⟩, low⟩
  · show Settles c g h (q p)
    rw [common_gain_iff c hc]
    intro A T hT
    rcases T.eq_empty_or_nonempty with rfl | hne
    · simpa using cash A
    · have hpos : (0:ℝ) < T.card := by exact_mod_cast hne.card_pos
      exact (le_div_iff₀ hpos).mp (low A T hT hne)
  · intro l hl
    have := (common_gain_iff c hc g h l).mp hl p.1 p.2 hp.1
    have hpos : (0:ℝ) < p.2.card := by exact_mod_cast hp.2.card_pos
    exact (le_div_iff₀ hpos).mpr this
end cut

/-- Loeb's argument from the three laws of provability and one fixed point. -/
theorem loeb {S : Type} (imp : S → S → S) (box : S → S) (Pr : S → Prop)
    (mp : ∀ a b, Pr (imp a b) → Pr a → Pr b)
    (k : ∀ a b, Pr (imp a (imp b a)))
    (s : ∀ a b c, Pr (imp (imp a (imp b c)) (imp (imp a b) (imp a c))))
    (D1 : ∀ a, Pr a → Pr (box a))
    (D2 : ∀ a b, Pr (imp (box (imp a b)) (imp (box a) (box b))))
    (D3 : ∀ a, Pr (imp (box a) (box (box a))))
    (phi L : S) (f1 : Pr (imp L (imp (box L) phi))) (f2 : Pr (imp (imp (box L) phi) L))
    (h : Pr (imp (box phi) phi)) : Pr phi := by
  have tr : ∀ a b c, Pr (imp a b) → Pr (imp b c) → Pr (imp a c) := fun a b c h1 h2 =>
    mp _ _ (mp _ _ (s a b c) (mp _ _ (k _ a) h2)) h1
  have s1 : Pr (imp (box L) (box (imp (box L) phi))) := mp _ _ (D2 _ _) (D1 _ f1)
  have s2 : Pr (imp (box L) (imp (box (box L)) (box phi))) := tr _ _ _ s1 (D2 _ _)
  have s3 : Pr (imp (box L) (box phi)) := mp _ _ (mp _ _ (s _ _ _) s2) (D3 L)
  have s4 : Pr (imp (box L) phi) := tr _ _ _ s3 h
  exact mp _ _ s4 (D1 _ (mp _ _ f2 s4))

/-- Two tests that are right equally often when they say yes and that miss equally often
    accuse the innocent equally often only if the base rates agree. -/
theorem fairness (p1 p2 v m F : ℝ) (h1 : 0 < p1) (h1' : p1 < 1) (h2 : 0 < p2) (h2' : p2 < 1)
    (hv : 0 < v) (hv' : v < 1) (hm : m < 1)
    (e1 : F * (1-p1) * v = p1 * (1-m) * (1-v)) (e2 : F * (1-p2) * v = p2 * (1-m) * (1-v)) :
    p1 = p2 := by
  have hF : 0 < F := by
    have : 0 < F * ((1-p1) * v) := by
      have : 0 < p1 * (1-m) * (1-v) := by
        apply mul_pos (mul_pos h1 (by linarith)) (by linarith)
      linarith
    have hy : 0 < (1-p1) * v := mul_pos (by linarith) hv
    by_contra hF
    push_neg at hF
    have := mul_nonneg (neg_nonneg.mpr hF) hy.le
    linarith
  have h3 : 0 < (1-m) * (1-v) := mul_pos (by linarith) (by linarith)
  have h4 : (p1 - p2) * (F * v + (1-m)*(1-v)) = 0 := by linarith
  rcases mul_eq_zero.mp h4 with h | h
  · linarith
  · have := mul_pos hF hv; linarith

/-- With a price above cost, discrimination raises the total only if more is sold. -/
theorem discrimination {m : ℕ} (U : Fin m → ℝ → ℝ) (p c : ℝ) (q q' : Fin m → ℝ)
    (hU : ∀ k, U k (q' k) ≤ U k (q k) + p * (q' k - q k))
    (hp : c ≤ p) (hQ : ∑ k, q' k ≤ ∑ k, q k) :
    ∑ k, (U k (q' k) - c * q' k) ≤ ∑ k, (U k (q k) - c * q k) := by
  have h1 : ∑ k, U k (q' k) ≤ ∑ k, (U k (q k) + p * (q' k - q k)) :=
    Finset.sum_le_sum fun k _ => hU k
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib] at *
  nlinarith

/-- A step of an agenda that everybody but one may like: no order protects any division. -/
theorem agenda_last {n : ℕ} (b y : Fin n → ℝ) (j : Fin n) (e : ℝ)
    (h1 : ∀ i, i ≠ j → b i ≤ e) (h2 : ∀ i, e < y i) :
    univ.erase j ⊆ univ.filter (fun i => b i < y i) := by
  intro i hi
  simp only [mem_erase, mem_filter, mem_univ, true_and, and_true] at *
  exact lt_of_le_of_lt (h1 i hi) (h2 i)
/-- What a person can be trusted to give: her cash, or less if she is tempted. -/
noncomputable def trust (g h ρ : ℝ) (δ : ℝ) : ℝ := min h ((1 - δ) * (h - ρ) + δ * g)

/-- The demand of trust, equation (79.3), solved for the net receipt. -/
theorem keeps_iff (g h ρ t δ : ℝ) (h1 : δ < 1) :
    ρ ≤ h + t + δ / (1 - δ) * (g + t) ↔ -((1 - δ) * (h - ρ) + δ * g) ≤ t := by
  have hp : 0 < 1 - δ := by linarith
  have e : (1 - δ) * (h + t + δ / (1 - δ) * (g + t)) = (1 - δ) * h + t + δ * g := by
    field_simp; ring
  constructor
  · intro H
    have := mul_le_mul_of_nonneg_left H hp.le
    rw [e] at this; linarith
  · intro H
    have : (1 - δ) * ρ ≤ (1 - δ) * (h + t + δ / (1 - δ) * (g + t)) := by rw [e]; linarith
    exact le_of_mul_le_mul_left this hp

/-- Theorem 79.5, the formula: payments that give everybody l, that everybody can pay and
under which nobody is tempted, exist if and only if no pair of groups forbids them. -/
theorem what_can_be_had (c : Fin n → Fin n → ℝ) (hc : ∀ i j, 0 ≤ c i j) (g h ρ : Fin n → ℝ)
    (δ : ℝ) (h1 : δ < 1) (l : ℝ) :
    (∃ f : Fin n → Fin n → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧
      ∀ i, l ≤ g i + net f i ∧ 0 ≤ h i + net f i ∧
        ρ i ≤ h i + net f i + δ / (1 - δ) * (g i + net f i)) ↔
    ∀ A T : Finset (Fin n), T ⊆ A →
      l * T.card ≤ ∑ i ∈ T, g i + ∑ i ∈ A \ T, trust (g i) (h i) (ρ i) δ + capIn c A := by
  rw [← common_gain_iff c hc g (fun i => trust (g i) (h i) (ρ i) δ) l]
  unfold Settles
  constructor
  · rintro ⟨f, hf, H⟩
    refine ⟨f, hf, fun i => ⟨(H i).1, ?_⟩⟩
    have a := (H i).2.1
    have b := (keeps_iff (g i) (h i) (ρ i) (net f i) δ h1).1 (H i).2.2
    have : - net f i ≤ trust (g i) (h i) (ρ i) δ := le_min (by linarith) (by linarith)
    show 0 ≤ trust (g i) (h i) (ρ i) δ + net f i
    linarith
  · rintro ⟨f, hf, H⟩
    refine ⟨f, hf, fun i => ⟨(H i).1, ?_, ?_⟩⟩
    · have a : 0 ≤ trust (g i) (h i) (ρ i) δ + net f i := (H i).2
      have b : trust (g i) (h i) (ρ i) δ ≤ h i := min_le_left _ _
      linarith
    · have a : 0 ≤ trust (g i) (h i) (ρ i) δ + net f i := (H i).2
      have b : trust (g i) (h i) (ρ i) δ ≤ (1 - δ) * (h i - ρ i) + δ * g i := min_le_right _ _
      exact (keeps_iff (g i) (h i) (ρ i) (net f i) δ h1).2 (by linarith)

/-- Theorem 79.6(i): if the horizon is long enough, distrust costs nothing. -/
theorem time_for_courts (c : Fin n → Fin n → ℝ) (g h ρ : Fin n → ℝ)
    (δ : ℝ) (h1 : δ < 1) (l : ℝ) (hl : ∀ i, (1 - δ) * (g i + ρ i - h i) ≤ l)
    (H : Settles c g h l) :
    ∃ f : Fin n → Fin n → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧
      ∀ i, l ≤ g i + net f i ∧ 0 ≤ h i + net f i ∧
        ρ i ≤ h i + net f i + δ / (1 - δ) * (g i + net f i) := by
  obtain ⟨f, hf, H⟩ := H
  refine ⟨f, hf, fun i => ⟨(H i).1, (H i).2, ?_⟩⟩
  apply (keeps_iff (g i) (h i) (ρ i) (net f i) δ h1).2
  have := hl i
  have := (H i).1
  nlinarith
end NWO

#print axioms NWO.payments_iff
#print axioms NWO.common_gain_iff
#print axioms NWO.largest_common_gain
#print axioms NWO.loeb
#print axioms NWO.fairness
#print axioms NWO.discrimination
#print axioms NWO.agenda_last
#print axioms NWO.keeps_iff
#print axioms NWO.what_can_be_had
#print axioms NWO.time_for_courts
