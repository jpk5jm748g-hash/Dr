/- Formal proofs, sixth part: time and chance as accounts (Theorem 79.9, finite trees). -/
import Mathlib
open Finset

namespace NWO6

section cut
variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- What account i receives less what it pays. -/
noncomputable def net (f : ι → ι → ℝ) (i : ι) : ℝ := ∑ j, (f j i - f i j)

/-- The capacity of all links that lead into A from outside. -/
noncomputable def capIn (c : ι → ι → ℝ) (A : Finset (ι)) : ℝ :=
  ∑ i ∈ A, ∑ j ∈ univ.filter (fun j => j ∉ A), c j i

theorem net_sum (f : ι → ι → ℝ) (A : Finset (ι)) :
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
noncomputable def sh (d : ι → ℝ) (f : ι → ι → ℝ) (i : ι) : ℝ :=
  max (d i - net f i) 0

/-- One payment changed by e. -/
noncomputable def bump (f : ι → ι → ℝ) (a b : ι) (e : ℝ) : ι → ι → ℝ :=
  fun x y => f x y + if x = a ∧ y = b then e else 0

theorem net_bump (f : ι → ι → ℝ) (a b : ι) (e : ℝ) (i : ι) :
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
theorem bump_lower (d : ι → ℝ) (f : ι → ι → ℝ) (a b : ι) (e : ℝ)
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
  have split : ∀ g : ι → ℝ, ∑ i, g i = g a + g b + ∑ i ∈ (univ.erase a).erase b, g i := by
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

theorem continuous_net (i : ι) : Continuous (fun f : ι → ι → ℝ => net f i) := by
  unfold net; fun_prop

/-- Payments within the capacities that give every account at least d exist
    if and only if no group needs more than what can flow into it. -/
theorem payments_iff (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (d : ι → ℝ) :
    (∃ f : ι → ι → ℝ, (∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j) ∧ ∀ i, d i ≤ net f i)
      ↔ ∀ A : Finset (ι), ∑ i ∈ A, d i ≤ capIn c A := by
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
    let K : Set (ι → ι → ℝ) := Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
    have hK : IsCompact K := isCompact_univ_pi (fun i => isCompact_univ_pi (fun j => isCompact_Icc))
    have hne : K.Nonempty := ⟨fun _ _ => 0, by
      intro i _ j _; exact ⟨le_refl _, hc i j⟩⟩
    have hcont : Continuous (fun f : ι → ι → ℝ => ∑ i, (sh d f i)^2) := by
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
    let A : Finset (ι) := univ.filter (fun i => 0 < sh d f i)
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


end cut

section tree
variable {E : Type} [Fintype E] [DecidableEq E]

/-- What is owed at the events of T, less what is owed at the events that follow them,
is what is owed where T is entered. `par e` is the event before e. -/
theorem entry (par : E → Option E) (d : E → ℝ) (T : Finset E)
    (closed : ∀ e p, par e = some p → p ∈ T → e ∈ T) :
    ∑ e ∈ T, (d e - ∑ c ∈ univ.filter (fun c => par c = some e), d c)
      = ∑ e ∈ T.filter (fun e => ∀ p ∈ T, par e ≠ some p), d e := by
  have h1 : ∑ e ∈ T, ∑ c ∈ univ.filter (fun c => par c = some e), d c
      = ∑ c ∈ T.filter (fun c => ¬ ∀ p ∈ T, par c ≠ some p), d c := by
    simp only [Finset.sum_filter]
    rw [Finset.sum_comm]
    have h2 : ∀ c, ∑ e ∈ T, (if par c = some e then d c else 0)
        = if (∃ p ∈ T, par c = some p) then d c else 0 := by
      intro c
      cases hc : par c with
      | none => simp
      | some q =>
        by_cases hq : q ∈ T
        · have : ∃ p ∈ T, some q = some p := ⟨q, hq, rfl⟩
          rw [if_pos this]
          simp only [Option.some.injEq]
          rw [Finset.sum_ite_eq T q (fun _ => d c), if_pos hq]
        · have : ¬ ∃ p ∈ T, some q = some p := by
            rintro ⟨p, hp, h⟩; exact hq (Option.some.inj h ▸ hp)
          rw [if_neg this]
          simp only [Option.some.injEq]
          rw [Finset.sum_ite_eq T q (fun _ => d c), if_neg hq]
    simp only [h2]
    rw [← Finset.sum_subset (Finset.subset_univ T)]
    · apply Finset.sum_congr rfl
      intro c _
      by_cases h : ∃ p ∈ T, par c = some p
      · rw [if_pos h, if_pos (by push_neg; exact h)]
      · rw [if_neg h, if_neg (by push_neg at h ⊢; exact h)]
    · intro c _ hc
      rw [if_neg]
      rintro ⟨p, hp, h⟩
      exact hc (closed c p h hp)
  rw [Finset.sum_sub_distrib, h1]
  have := Finset.sum_filter_add_sum_filter_not T (fun e => ∀ p ∈ T, par e ≠ some p) d
  linarith
end tree
end NWO6

#print axioms NWO6.payments_iff
#print axioms NWO6.entry
