/- Formal proofs: alliances (Theorem 79.8(i)), by the least distance between two sets. -/
import Mathlib
import NWO6
open Finset
open NWO6 (net capIn net_sum bump net_bump continuous_net)

namespace NWO24
variable {ι : Type} [Fintype ι] [DecidableEq ι]

def Box (c f : ι → ι → ℝ) : Prop := ∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j

def e1 (a b i : ι) : ℝ := (if i = b then 1 else 0) - (if i = a then 1 else 0)

theorem quad (d : ι → ℝ) {a b : ι} (hab : a ≠ b) (η : ℝ) :
    ∑ i, (d i + η * e1 a b i) ^ 2 = ∑ i, d i ^ 2 + 2 * η * (d b - d a) + 2 * η ^ 2 := by
  have h1 : ∑ i, d i * e1 a b i = d b - d a := by
    simp [e1, mul_sub, Finset.sum_sub_distrib]
  have h2 : ∑ i, e1 a b i ^ 2 = 2 := by
    have : ∀ i, e1 a b i ^ 2 = (if i = b then 1 else 0) + (if i = a then (1:ℝ) else 0) := by
      intro i; unfold e1
      by_cases h : i = b
      · have : i ≠ a := fun h' => hab (h'.symm.trans h)
        rw [if_pos h, if_neg this]; norm_num
      · rw [if_neg h]; split_ifs <;> norm_num
    simp only [this, Finset.sum_add_distrib]
    simp; norm_num
  have h3 : ∀ i, (d i + η * e1 a b i) ^ 2
      = d i ^ 2 + 2 * η * (d i * e1 a b i) + η ^ 2 * e1 a b i ^ 2 := by intro i; ring
  simp only [h3, Finset.sum_add_distrib, ← Finset.mul_sum, h1, h2]
  ring

theorem quad1 (d : ι → ℝ) (a : ι) (η : ℝ) :
    ∑ i, (d i + if i = a then η else 0) ^ 2 = ∑ i, d i ^ 2 + 2 * η * d a + η ^ 2 := by
  have h3 : ∀ i, (d i + if i = a then η else 0) ^ 2
      = d i ^ 2 + (if i = a then 2 * η * d i + η ^ 2 else 0) := by
    intro i; split_ifs <;> ring
  simp only [h3, Finset.sum_add_distrib]
  simp; ring

/-- finitely many positive numbers have a positive lower bound -/
theorem small {α : Type} (S : Finset α) (s : α → ℝ) (h : ∀ x ∈ S, 0 < s x) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ S, ε ≤ s x := by
  classical
  rcases S.eq_empty_or_nonempty with rfl | hn
  · exact ⟨1, one_pos, by simp⟩
  · obtain ⟨m, hm, hb⟩ := Finset.exists_min_image S s hn
    exact ⟨s m, h m hm, hb⟩

theorem no_gain (x η S : ℝ) (h0 : 0 < η) (h1 : η ≤ x / 2)
    (h : S ≤ S + 2 * η * (0 - x) + 2 * η ^ 2) : False := by nlinarith

/-- Net receipts that give every group at least r exist if and only if no group needs more than
what can flow into it, for every r that grows with company. -/
theorem groups_iff (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (r : Finset ι → ℝ) (r0 : r ∅ = 0)
    (sup : ∀ X Y, r X + r Y ≤ r (X ∪ Y) + r (X ∩ Y)) :
    (∃ f, Box c f ∧ ∀ A, r A ≤ ∑ i ∈ A, net f i) ↔ ∀ A, r A ≤ capIn c A := by
  classical
  constructor
  · rintro ⟨f, hf, h⟩ A
    refine (h A).trans ?_
    rw [net_sum]; unfold capIn
    apply Finset.sum_le_sum; intro i _
    apply Finset.sum_le_sum; intro j _
    linarith [(hf j i).2, (hf i j).1]
  intro h
  set C : ℝ := ∑ i, ∑ j, c j i with hC
  set B : ℝ := 1 + C + ∑ X : Finset ι, |r X| with hB
  have hC0 : 0 ≤ C := Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => hc j i
  have hR0 : 0 ≤ ∑ X : Finset ι, |r X| := Finset.sum_nonneg fun _ _ => abs_nonneg _
  have hrB : ∀ X, r X ≤ B := by
    intro X
    have : |r X| ≤ ∑ X : Finset ι, |r X| :=
      Finset.single_le_sum (f := fun X => |r X|) (fun _ _ => abs_nonneg _) (mem_univ X)
    linarith [le_abs_self (r X)]
  have netC : ∀ f, Box c f → ∀ i, net f i ≤ C := by
    intro f hf i
    have h1 : net f i ≤ ∑ j, c j i := by
      unfold net
      exact Finset.sum_le_sum fun j _ => by linarith [(hf j i).2, (hf i j).1]
    have h2 : ∑ j, c j i ≤ C :=
      Finset.single_le_sum (f := fun i => ∑ j, c j i)
        (fun i _ => Finset.sum_nonneg fun j _ => hc j i) (mem_univ i)
    linarith
  let K : Set (ι → ι → ℝ) := Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
  let U : Set (ι → ℝ) := Set.pi Set.univ (fun i => Set.Icc (r {i}) B)
  let Q : Set ((ι → ℝ) × (ι → ι → ℝ)) := (U ×ˢ K) ∩ {z | ∀ X : Finset ι, r X ≤ ∑ i ∈ X, z.1 i}
  have hcl : IsClosed {z : (ι → ℝ) × (ι → ι → ℝ) | ∀ X : Finset ι, r X ≤ ∑ i ∈ X, z.1 i} := by
    have : {z : (ι → ℝ) × (ι → ι → ℝ) | ∀ X : Finset ι, r X ≤ ∑ i ∈ X, z.1 i}
        = ⋂ X : Finset ι, {z | r X ≤ ∑ i ∈ X, z.1 i} := by ext z; simp
    rw [this]
    exact isClosed_iInter fun X => isClosed_le continuous_const
      (continuous_finset_sum _ fun i _ => (continuous_apply i).comp continuous_fst)
  have hQ : IsCompact Q :=
    ((isCompact_univ_pi fun i => isCompact_Icc).prod
      (isCompact_univ_pi fun i => isCompact_univ_pi fun j => isCompact_Icc)).inter_right hcl
  have memQ : ∀ u f, Box c f → (∀ X : Finset ι, r X ≤ ∑ i ∈ X, u i) → (∀ i, u i ≤ B) → (u, f) ∈ Q := by
    intro u f hf h1 h2
    refine ⟨⟨fun i _ => ⟨?_, h2 i⟩, fun i _ j _ => hf i j⟩, h1⟩
    simpa using h1 {i}
  have hne : Q.Nonempty := by
    refine ⟨(fun _ => B, fun _ _ => 0), memQ _ _ (fun i j => ⟨le_rfl, hc i j⟩) ?_ (fun _ => le_rfl)⟩
    intro X
    rcases X.eq_empty_or_nonempty with rfl | hX
    · simp [r0]
    · have h1 : (1:ℝ) ≤ X.card := by exact_mod_cast hX.card_pos
      have h2 := hrB X
      have h3 : 0 ≤ B := by linarith
      simp only [Finset.sum_const, nsmul_eq_mul]
      nlinarith
  have hcont : Continuous (fun z : (ι → ℝ) × (ι → ι → ℝ) => ∑ i, (z.1 i - net z.2 i) ^ 2) := by
    apply continuous_finset_sum; intro i _
    exact (((continuous_apply i).comp continuous_fst).sub
      ((continuous_net i).comp continuous_snd)).pow 2
  obtain ⟨⟨u, f⟩, hz, hm⟩ := hQ.exists_isMinOn hne hcont.continuousOn
  have hf : Box c f := fun i j => hz.1.2 i trivial j trivial
  have hu : ∀ X : Finset ι, r X ≤ ∑ i ∈ X, u i := hz.2
  have huB : ∀ i, u i ≤ B := fun i => (hz.1.1 i trivial).2
  have hmin : ∀ (u' : ι → ℝ) (f' : ι → ι → ℝ), Box c f' → (∀ X : Finset ι, r X ≤ ∑ i ∈ X, u' i) → (∀ i, u' i ≤ B) →
      ∑ i, (u i - net f i) ^ 2 ≤ ∑ i, (u' i - net f' i) ^ 2 :=
    fun u' f' h1 h2 h3 => hm (memQ u' f' h1 h2 h3)
  set d : ι → ℝ := fun i => u i - net f i with hd
  -- nobody is short
  have d0 : ∀ a, 0 ≤ d a := by
    intro a
    by_contra hneg
    push_neg at hneg
    have := hmin (fun i => u i + if i = a then -d a else 0) f hf ?_ ?_
    · have e : ∀ i, (u i + if i = a then -d a else 0) - net f i = d i + if i = a then -d a else 0 := by
        intro i; simp only [hd]; ring
      simp only [e] at this
      rw [quad1] at this
      nlinarith
    · intro X
      refine (hu X).trans (Finset.sum_le_sum fun i _ => ?_)
      split_ifs <;> linarith
    · intro i
      show u i + (if i = a then -d a else 0) ≤ B
      split_ifs with hi
      · subst hi
        have := netC f hf i
        simp only [hd]; linarith
      · linarith [huB i]
  -- tight groups
  let Tight : Finset ι → Prop := fun X => ∑ i ∈ X, u i = r X
  have tight_op : ∀ X Y, Tight X → Tight Y → Tight (X ∪ Y) ∧ Tight (X ∩ Y) := by
    intro X Y hX hY
    have h1 := Finset.sum_union_inter (s₁ := X) (s₂ := Y) (f := u)
    have h2 := sup X Y
    have h3 := hu (X ∪ Y)
    have h4 := hu (X ∩ Y)
    have h5 : ∑ i ∈ X, u i = r X := hX
    have h6 : ∑ i ∈ Y, u i = r Y := hY
    constructor
    · show ∑ i ∈ X ∪ Y, u i = r (X ∪ Y); linarith
    · show ∑ i ∈ X ∩ Y, u i = r (X ∩ Y); linarith
  have own : ∀ b, 0 < d b → ∃ X, b ∈ X ∧ Tight X := by
    intro b hb
    by_contra hcon
    push_neg at hcon
    obtain ⟨ε, he, hε⟩ := small (univ.filter fun X : Finset ι => b ∈ X)
      (fun X => ∑ i ∈ X, u i - r X) (by
        intro X hX
        have h1 := hcon X (mem_filter.1 hX).2
        have h2 := lt_of_le_of_ne (hu X) (Ne.symm h1)
        exact sub_pos.2 h2)
    set η := min ε (d b) with hη
    have h0 : 0 < η := lt_min he hb
    have := hmin (fun i => u i + if i = b then -η else 0) f hf ?_ ?_
    · have e : ∀ i, (u i + if i = b then -η else 0) - net f i = d i + if i = b then -η else 0 := by
        intro i; simp only [hd]; ring
      simp only [e] at this
      rw [quad1] at this
      have : η ≤ d b := min_le_right _ _
      nlinarith
    · intro X
      rw [Finset.sum_add_distrib, Finset.sum_ite_eq' X b]
      split_ifs with hX
      · have := hε X (by simp [hX])
        have : η ≤ ε := min_le_left _ _
        linarith
      · linarith [hu X]
    · intro i
      show u i + (if i = b then -η else 0) ≤ B
      split_ifs <;> linarith [huB i]
  have apart : ∀ a b, d a = 0 → 0 < d b → ∃ X, b ∈ X ∧ a ∉ X ∧ Tight X := by
    intro a b ha hb
    have hab : b ≠ a := by rintro rfl; linarith
    by_contra hcon
    push_neg at hcon
    obtain ⟨ε, he, hε⟩ := small (univ.filter fun X : Finset ι => b ∈ X ∧ a ∉ X)
      (fun X => ∑ i ∈ X, u i - r X) (by
        intro X hX
        have hX' := (mem_filter.1 hX).2
        have h1 := hcon X hX'.1 hX'.2
        have h2 := lt_of_le_of_ne (hu X) (Ne.symm h1)
        exact sub_pos.2 h2)
    set η := min ε (min 1 (d b / 2)) with hη
    have h0 : 0 < η := lt_min he (lt_min one_pos (half_pos hb))
    have h1 : η ≤ ε := min_le_left _ _
    have h2 : η ≤ 1 := (min_le_right _ _).trans (min_le_left _ _)
    have h3 : η ≤ d b / 2 := (min_le_right _ _).trans (min_le_right _ _)
    have := hmin (fun i => u i + η * e1 b a i) f hf ?_ ?_
    · have e : ∀ i, (u i + η * e1 b a i) - net f i = d i + η * e1 b a i := by
        intro i; simp only [hd]; ring
      simp only [e] at this
      rw [quad d hab, ha] at this
      exact no_gain _ _ _ h0 h3 this
    · intro X
      have e : ∑ i ∈ X, (u i + η * e1 b a i)
          = ∑ i ∈ X, u i + η * ((if a ∈ X then 1 else 0) - (if b ∈ X then 1 else 0)) := by
        rw [Finset.sum_add_distrib, ← Finset.mul_sum]
        simp only [e1, Finset.sum_sub_distrib, Finset.sum_ite_eq']
      rw [e]
      have hX := hu X
      by_cases h5 : a ∈ X
      · rw [if_pos h5]; split_ifs <;> nlinarith
      · by_cases h6 : b ∈ X
        · have := hε X (by simp [h5, h6])
          rw [if_neg h5, if_pos h6]; linarith
        · rw [if_neg h5, if_neg h6]; linarith
    · intro i
      show u i + η * e1 b a i ≤ B
      by_cases hi : i = a
      · subst hi
        have h7 := netC f hf i
        have h8 : u i = net f i := by simp only [hd] at ha; linarith
        simp only [e1, if_true, if_neg hab.symm]
        linarith
      · simp only [e1, if_neg hi]
        have := huB i
        split_ifs <;> linarith
  -- full links
  have full : ∀ a b, d a = 0 → 0 < d b → f a b = c a b ∧ f b a = 0 := by
    intro a b ha hb
    have hab : b ≠ a := by rintro rfl; linarith
    have go : ∀ (f' : ι → ι → ℝ) (η : ℝ), 0 < η → η ≤ d b / 2 → Box c f' →
        (∀ i, net f' i = net f i + (if i = b then η else 0) - (if i = a then η else 0)) → False := by
      intro f' η h0 h1 hb' hn
      have := hmin u f' hb' hu huB
      have e : ∀ i, u i - net f' i = d i + η * e1 b a i := by
        intro i; rw [hn i]; simp only [hd, e1]; split_ifs <;> ring
      simp only [e] at this
      have h5 : ∑ i, (u i - net f i) ^ 2 = ∑ i, d i ^ 2 := rfl
      rw [quad d hab, ha, h5] at this
      exact no_gain _ _ _ h0 h1 this
    constructor
    · by_contra hne'
      have hlt : f a b < c a b := lt_of_le_of_ne (hf a b).2 hne'
      set η := min (c a b - f a b) (d b / 2) with hη
      have h0 : 0 < η := lt_min (sub_pos.2 hlt) (half_pos hb)
      have h1 : η ≤ c a b - f a b := min_le_left _ _
      refine go (bump f a b η) η h0 (min_le_right _ _) ?_ (fun i => net_bump f a b η i)
      intro i j
      by_cases hij : i = a ∧ j = b
      · obtain ⟨rfl, rfl⟩ := hij
        simp only [bump, and_self, if_true]
        constructor <;> linarith [(hf i j).1]
      · simp only [bump, hij, if_false, add_zero]; exact hf i j
    · by_contra hne'
      have hlt : 0 < f b a := lt_of_le_of_ne (hf b a).1 (Ne.symm hne')
      set η := min (f b a) (d b / 2) with hη
      have h0 : 0 < η := lt_min hlt (half_pos hb)
      have h1 : η ≤ f b a := min_le_left _ _
      refine go (bump f b a (-η)) η h0 (min_le_right _ _) ?_ ?_
      · intro i j
        by_cases hij : i = b ∧ j = a
        · obtain ⟨rfl, rfl⟩ := hij
          simp only [bump, and_self, if_true]
          constructor <;> linarith [(hf i j).2]
        · simp only [bump, hij, if_false, add_zero]; exact hf i j
      · intro i; rw [net_bump]; split_ifs <;> ring
  let A : Finset ι := univ.filter fun i => 0 < d i
  have memA : ∀ i, i ∈ A ↔ 0 < d i := by intro i; simp [A]
  have zero : ∀ i, i ∉ A → d i = 0 := by
    intro i hi; rw [memA] at hi; exact le_antisymm (not_lt.1 hi) (d0 i)
  have inside : ∀ b, 0 < d b → ∃ Y, b ∈ Y ∧ Y ⊆ A ∧ Tight Y := by
    intro b hb
    have : ∀ S : Finset ι, (∀ a ∈ S, d a = 0) → ∃ Y, b ∈ Y ∧ (∀ a ∈ S, a ∉ Y) ∧ Tight Y := by
      intro S
      induction S using Finset.induction_on with
      | empty => intro _; obtain ⟨X, h1, h2⟩ := own b hb; exact ⟨X, h1, by simp, h2⟩
      | insert _ ih =>
        rename_i a S _
        intro hS
        obtain ⟨Y, h1, h2, h3⟩ := ih fun x hx => hS x (mem_insert_of_mem hx)
        obtain ⟨X, h4, h5, h6⟩ := apart a b (hS a (mem_insert_self _ _)) hb
        refine ⟨Y ∩ X, mem_inter.2 ⟨h1, h4⟩, ?_, (tight_op Y X h3 h6).2⟩
        intro x hx hxY
        rw [mem_inter] at hxY
        rcases mem_insert.1 hx with rfl | hx
        · exact h5 hxY.2
        · exact h2 x hx hxY.1
    obtain ⟨Y, h1, h2, h3⟩ := this (univ.filter fun i => i ∉ A) (by
      intro a ha; exact zero a (mem_filter.1 ha).2)
    refine ⟨Y, h1, ?_, h3⟩
    intro x hx
    by_contra hxA
    exact h2 x (by simp [hxA]) hx
  have tightA : Tight A := by
    have : ∀ S : Finset ι, S ⊆ A → ∃ Y, S ⊆ Y ∧ Y ⊆ A ∧ Tight Y := by
      intro S
      induction S using Finset.induction_on with
      | empty => intro _; exact ⟨∅, Finset.Subset.refl _, Finset.empty_subset _, by simp [Tight, r0]⟩
      | insert _ ih =>
        rename_i a S _
        intro hS
        obtain ⟨Y, h1, h2, h3⟩ := ih fun x hx => hS (mem_insert_of_mem hx)
        obtain ⟨X, h4, h5, h6⟩ := inside a ((memA a).1 (hS (mem_insert_self _ _)))
        refine ⟨Y ∪ X, ?_, Finset.union_subset h2 h5, (tight_op Y X h3 h6).1⟩
        intro x hx
        rcases mem_insert.1 hx with rfl | hx
        · exact mem_union_right _ h4
        · exact mem_union_left _ (h1 hx)
    obtain ⟨Y, h1, h2, h3⟩ := this A (Finset.Subset.refl _)
    rwa [Finset.Subset.antisymm h1 h2]
  have hcut : ∑ i ∈ A, net f i = capIn c A := by
    rw [net_sum]; unfold capIn
    apply Finset.sum_congr rfl; intro i hi
    apply Finset.sum_congr rfl; intro j hj
    have := full j i (zero j (mem_filter.1 hj).2) ((memA i).1 hi)
    rw [this.1, this.2, sub_zero]
  have hs : ∑ i ∈ A, d i = r A - capIn c A := by
    have : ∑ i ∈ A, u i = r A := tightA
    simp only [hd, Finset.sum_sub_distrib]; linarith
  have empty : A = ∅ := by
    by_contra hA
    have : 0 < ∑ i ∈ A, d i :=
      Finset.sum_pos (fun i hi => (memA i).1 hi) (Finset.nonempty_iff_ne_empty.2 hA)
    linarith [h A]
  have same : ∀ i, u i = net f i := by
    intro i
    have := zero i (by rw [empty]; simp)
    simp only [hd] at this; linarith
  refine ⟨f, hf, fun X => ?_⟩
  rw [← Finset.sum_congr rfl (fun i _ => same i)]
  exact hu X

/-- the cheapest way to cover B with single persons at the price m and one group at the price φ -/
noncomputable def G (m : ι → ℝ) (φ : Finset ι → ℝ) (B : Finset ι) : ℝ :=
  B.powerset.inf' ⟨∅, Finset.empty_mem_powerset B⟩ (fun C => ∑ i ∈ B \ C, m i + φ C)

theorem le_G (m : ι → ℝ) (φ : Finset ι → ℝ) (B : Finset ι) (x : ℝ) :
    x ≤ G m φ B ↔ ∀ C, C ⊆ B → x ≤ ∑ i ∈ B \ C, m i + φ C := by
  unfold G; rw [Finset.le_inf'_iff]; simp only [Finset.mem_powerset]

theorem G_le (m : ι → ℝ) (φ : Finset ι → ℝ) {B C : Finset ι} (h : C ⊆ B) :
    G m φ B ≤ ∑ i ∈ B \ C, m i + φ C := (le_G m φ B _).1 le_rfl C h

theorem G_empty (m : ι → ℝ) (φ : Finset ι → ℝ) : G m φ ∅ = φ ∅ := by
  apply le_antisymm
  · simpa using G_le m φ (Finset.Subset.refl (∅ : Finset ι))
  · rw [le_G]; intro C hC; rw [Finset.subset_empty.1 hC]; simp

theorem G_sub (m : ι → ℝ) (φ : Finset ι → ℝ)
    (hφ : ∀ X Y, φ (X ∪ Y) + φ (X ∩ Y) ≤ φ X + φ Y) (A B : Finset ι) :
    G m φ (A ∪ B) + G m φ (A ∩ B) ≤ G m φ A + G m φ B := by
  obtain ⟨X, hX, eX⟩ := Finset.exists_mem_eq_inf' ⟨∅, Finset.empty_mem_powerset A⟩
    (fun C => ∑ i ∈ A \ C, m i + φ C)
  obtain ⟨Y, hY, eY⟩ := Finset.exists_mem_eq_inf' ⟨∅, Finset.empty_mem_powerset B⟩
    (fun C => ∑ i ∈ B \ C, m i + φ C)
  rw [Finset.mem_powerset] at hX hY
  have eX' : G m φ A = ∑ i ∈ A \ X, m i + φ X := eX
  have eY' : G m φ B = ∑ i ∈ B \ Y, m i + φ Y := eY
  have u : X ∪ Y ⊆ A ∪ B := Finset.union_subset_union hX hY
  have v : X ∩ Y ⊆ A ∩ B := Finset.inter_subset_inter hX hY
  have g1 := G_le m φ u
  have g2 := G_le m φ v
  have e1 := Finset.sum_sdiff (f := m) u
  have e2 := Finset.sum_sdiff (f := m) v
  have e3 := Finset.sum_sdiff (f := m) hX
  have e4 := Finset.sum_sdiff (f := m) hY
  have a1 := Finset.sum_union_inter (s₁ := A) (s₂ := B) (f := m)
  have a2 := Finset.sum_union_inter (s₁ := X) (s₂ := Y) (f := m)
  have := hφ X Y
  linarith

/-- what the group C as a whole can be trusted with -/
noncomputable def K0 (g h : ι → ℝ) (ρ v : Finset ι → ℝ) (δ : ℝ) (C : Finset ι) : ℝ :=
  (1 - δ) * (∑ i ∈ C, h i - ρ C) + δ * (∑ i ∈ C, g i - v C)

/-- the condition of one group, solved for what it receives -/
theorem group_keeps (H Γ t ρ v δ : ℝ) (h1 : δ < 1) :
    ρ ≤ H + t + δ / (1 - δ) * (Γ + t - v) ↔ -t ≤ (1 - δ) * (H - ρ) + δ * (Γ - v) := by
  have hp : 0 < 1 - δ := by linarith
  have e : (1 - δ) * (H + t + δ / (1 - δ) * (Γ + t - v)) = (1 - δ) * H + t + δ * (Γ - v) := by
    field_simp; ring
  constructor
  · intro h
    have := mul_le_mul_of_nonneg_left h hp.le
    rw [e] at this; linarith
  · intro h
    have : (1 - δ) * ρ ≤ (1 - δ) * (H + t + δ / (1 - δ) * (Γ + t - v)) := by rw [e]; linarith
    exact le_of_mul_le_mul_left this hp

/-- Theorem 79.8(i) in full: K(B) is `G h (K0 g h ρ v δ) B`. -/
theorem alliances (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (g h : ι → ℝ) (ρ v : Finset ι → ℝ)
    (δ : ℝ) (h1 : δ < 1) (ρ0 : ρ ∅ = 0) (v0 : v ∅ = 0)
    (company : ∀ X Y, ((1 - δ) * ρ X + δ * v X) + ((1 - δ) * ρ Y + δ * v Y)
      ≤ ((1 - δ) * ρ (X ∪ Y) + δ * v (X ∪ Y)) + ((1 - δ) * ρ (X ∩ Y) + δ * v (X ∩ Y))) (l : ℝ) :
    (∃ f, Box c f ∧ (∀ i, l ≤ g i + net f i ∧ 0 ≤ h i + net f i) ∧
      ∀ B : Finset ι, ρ B ≤ ∑ i ∈ B, h i + ∑ i ∈ B, net f i
        + δ / (1 - δ) * (∑ i ∈ B, g i + ∑ i ∈ B, net f i - v B)) ↔
    ∀ A T : Finset ι, T ⊆ A →
      l * T.card ≤ ∑ i ∈ T, g i + G h (K0 g h ρ v δ) (A \ T) + capIn c A := by
  set k0 := K0 g h ρ v δ with hk0
  have k00 : k0 ∅ = 0 := by simp [hk0, K0, ρ0, v0]
  have k0sub : ∀ X Y, k0 (X ∪ Y) + k0 (X ∩ Y) ≤ k0 X + k0 Y := by
    intro X Y
    have a1 := Finset.sum_union_inter (s₁ := X) (s₂ := Y) (f := h)
    have a2 := Finset.sum_union_inter (s₁ := X) (s₂ := Y) (f := g)
    have a3 := company X Y
    have a1' : (1 - δ) * (∑ i ∈ X ∪ Y, h i + ∑ i ∈ X ∩ Y, h i)
        = (1 - δ) * (∑ i ∈ X, h i + ∑ i ∈ Y, h i) := by rw [a1]
    have a2' : δ * (∑ i ∈ X ∪ Y, g i + ∑ i ∈ X ∩ Y, g i)
        = δ * (∑ i ∈ X, g i + ∑ i ∈ Y, g i) := by rw [a2]
    simp only [hk0, K0]
    linarith
  set k := G h k0 with hk
  have ksub := G_sub h k0 k0sub
  have k_0 : k ∅ = 0 := by rw [hk, G_empty, k00]
  set m : ι → ℝ := fun i => g i - l with hm
  have rsub := G_sub m k ksub
  have r_0 : G m k ∅ = 0 := by rw [G_empty, k_0]
  have main := groups_iff c hc (fun A => -G m k A) (by simp only [r_0, neg_zero])
    (fun X Y => by have := rsub X Y; simp only; linarith)
  have right : (∀ A, -G m k A ≤ capIn c A) ↔ ∀ A T : Finset ι, T ⊆ A →
      l * T.card ≤ ∑ i ∈ T, g i + k (A \ T) + capIn c A := by
    have sm : ∀ T : Finset ι, ∑ i ∈ T, m i = ∑ i ∈ T, g i - l * T.card := by
      intro T; simp only [hm, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]; ring
    constructor
    · intro H A T hT
      have a := G_le m k (Finset.sdiff_subset (s := A) (t := T))
      rw [Finset.sdiff_sdiff_eq_self hT, sm] at a
      linarith [H A]
    · intro H A
      have : -capIn c A ≤ G m k A := by
        rw [le_G]; intro C hC
        have a := H A (A \ C) Finset.sdiff_subset
        rw [Finset.sdiff_sdiff_eq_self hC] at a
        rw [sm]; linarith
      linarith
  rw [← right, ← main]
  constructor
  · rintro ⟨f, hf, h2, h3⟩
    refine ⟨f, hf, fun A => ?_⟩
    have a1 : ∀ B : Finset ι, -∑ i ∈ B, net f i ≤ k B := by
      intro B
      rw [hk, le_G]; intro C hC
      have b1 := (group_keeps _ _ _ _ _ _ h1).1 (h3 C)
      have b2 := Finset.sum_sdiff (f := fun i => net f i) hC
      have b3 : -∑ i ∈ B \ C, net f i ≤ ∑ i ∈ B \ C, h i := by
        rw [← Finset.sum_neg_distrib]
        exact Finset.sum_le_sum fun i _ => by linarith [(h2 i).2]
      have b4 : k0 C = (1 - δ) * (∑ i ∈ C, h i - ρ C) + δ * (∑ i ∈ C, g i - v C) := rfl
      rw [b4]; linarith
    have : -∑ i ∈ A, net f i ≤ G m k A := by
      rw [le_G]; intro C hC
      have b2 := Finset.sum_sdiff (f := fun i => net f i) hC
      have b3 : -∑ i ∈ A \ C, net f i ≤ ∑ i ∈ A \ C, m i := by
        rw [← Finset.sum_neg_distrib]
        exact Finset.sum_le_sum fun i _ => by simp only [hm]; linarith [(h2 i).1]
      linarith [a1 C]
    simp only; linarith
  · rintro ⟨f, hf, H⟩
    have a0 : ∀ A : Finset ι, -∑ i ∈ A, net f i ≤ G m k A := fun A => by
      have := H A; simp only at this; linarith
    have a1 : ∀ B : Finset ι, -∑ i ∈ B, net f i ≤ k B := by
      intro B
      have := (le_G m k B _).1 (a0 B) B (Finset.Subset.refl _)
      simpa using this
    refine ⟨f, hf, fun i => ⟨?_, ?_⟩, fun B => ?_⟩
    · have := (le_G m k {i} _).1 (a0 {i}) ∅ (Finset.empty_subset _)
      simp only [Finset.sum_singleton, Finset.sdiff_empty, k_0, add_zero, hm] at this
      linarith
    · have := (le_G h k0 {i} _).1 (a1 {i}) ∅ (Finset.empty_subset _)
      simp only [Finset.sum_singleton, Finset.sdiff_empty, k00, add_zero] at this
      linarith
    · have := (le_G h k0 B _).1 (a1 B) B (Finset.Subset.refl _)
      rw [Finset.sdiff_self, Finset.sum_empty, zero_add] at this
      exact (group_keeps _ _ _ _ _ _ h1).2 this
end NWO24
#print axioms NWO24.groups_iff
#print axioms NWO24.alliances
