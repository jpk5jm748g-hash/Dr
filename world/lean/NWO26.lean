/- Formal proofs: the narrowest place (Theorem 79.1(i)) and the price of distrust (Theorem 79.6). -/
import Mathlib
import NWO3
open Finset

namespace NWO26

/-- Theorem 79.1(i), finitely many requirements: if no choice meets all of them beyond Λ, there are
weights under which no choice brings the weighted sum beyond Λ. -/
theorem weights {E : Type} [AddCommGroup E] [Module ℝ E] {r : ℕ} (K : Set E) (hK : K.Nonempty)
    (hcK : Convex ℝ K) (L : Fin r → E → ℝ) (hL : ∀ i, ConcaveOn ℝ K (L i)) (Λ : ℝ)
    (h : ∀ x ∈ K, ∃ i, L i x ≤ Λ) :
    ∃ w : Fin r → ℝ, (∀ i, 0 ≤ w i) ∧ ∑ i, w i = 1 ∧ ∀ x ∈ K, ∑ i, w i * L i x ≤ Λ := by
  classical
  let C : Set (Fin r → ℝ) := {v | ∃ x ∈ K, ∀ i, v i < L i x - Λ}
  have hC : Convex ℝ C := by
    rintro v ⟨x, hx, h1⟩ u ⟨y, hy, h2⟩ a b ha hb hab
    refine ⟨a • x + b • y, hcK hx hy ha hb hab, fun i => ?_⟩
    have h3 := (hL i).2 hx hy ha hb hab
    simp only [smul_eq_mul] at h3
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    have e : a * Λ + b * Λ = Λ := by rw [← add_mul, hab, one_mul]
    rcases eq_or_lt_of_le ha with rfl | ha'
    · have : b = 1 := by linarith
      subst this
      have := h2 i; linarith
    · have h4 := mul_lt_mul_of_pos_left (h1 i) ha'
      have h5 := mul_le_mul_of_nonneg_left (h2 i).le hb
      linarith
  have oC : IsOpen C := by
    have : C = ⋃ x ∈ K, ⋂ i, {v : Fin r → ℝ | v i < L i x - Λ} := by
      ext v; simp [C]
    rw [this]
    exact isOpen_biUnion fun x _ => isOpen_iInter_of_finite fun i =>
      isOpen_lt (continuous_apply i) continuous_const
  have n0 : (0 : Fin r → ℝ) ∉ C := by
    rintro ⟨x, hx, h1⟩
    obtain ⟨i, hi⟩ := h x hx
    have := h1 i
    simp only [Pi.zero_apply] at this; linarith
  obtain ⟨f, hf⟩ := geometric_hahn_banach_open_point hC oC n0
  simp only [map_zero] at hf
  let q : Fin r → ℝ := fun i => f (Pi.single i 1)
  have rep : ∀ v : Fin r → ℝ, f v = ∑ i, q i * v i := by
    intro v
    have : v = ∑ i, v i • (Pi.single i (1:ℝ) : Fin r → ℝ) := by
      ext j
      simp [Finset.sum_apply, Pi.single_apply]
    conv_lhs => rw [this]
    rw [map_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [map_smul, smul_eq_mul, mul_comm]
  obtain ⟨x0, hx0⟩ := hK
  let v0 : Fin r → ℝ := fun i => L i x0 - Λ - 1
  have hv0 : v0 ∈ C := ⟨x0, hx0, fun i => by simp only [v0]; linarith⟩
  have q0 : ∀ i, 0 ≤ q i := by
    intro i
    by_contra hneg
    push_neg at hneg
    have hfv := hf v0 hv0
    let M : ℝ := f v0 / q i
    have hM : 0 < M := div_pos_of_neg_of_neg hfv hneg
    have hin : v0 - M • (Pi.single i (1:ℝ) : Fin r → ℝ) ∈ C := by
      refine ⟨x0, hx0, fun j => ?_⟩
      have : 0 ≤ M * (Pi.single i (1:ℝ) : Fin r → ℝ) j := by
        rw [Pi.single_apply]; split_ifs <;> simp [hM.le]
      simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, v0]
      linarith
    have := hf _ hin
    rw [map_sub, map_smul, smul_eq_mul] at this
    have e : M * f (Pi.single i 1) = f v0 := div_mul_cancel₀ _ hneg.ne
    rw [e] at this; linarith
  have qs : 0 < ∑ i, q i := by
    rcases eq_or_lt_of_le (Finset.sum_nonneg fun i (_ : i ∈ univ) => q0 i) with h2 | h2
    · exfalso
      have h3 : ∀ i, q i = 0 := fun i =>
        (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => q0 i)).1 h2.symm i (mem_univ i)
      have := hf v0 hv0
      rw [rep] at this
      simp [h3] at this
    · exact h2
  refine ⟨fun i => q i / ∑ j, q j, fun i => div_nonneg (q0 i) qs.le, ?_, ?_⟩
  · rw [← Finset.sum_div, div_self qs.ne']
  · intro x hx
    have key : ∑ i, q i * L i x ≤ Λ * ∑ i, q i := by
      by_contra hcon
      push_neg at hcon
      let ε : ℝ := (∑ i, q i * L i x - Λ * ∑ i, q i) / ∑ i, q i
      have hε : 0 < ε := div_pos (by linarith) qs
      have := hf (fun i => L i x - Λ - ε) ⟨x, hx, fun i => by simp only; linarith⟩
      rw [rep] at this
      have e : ∑ i, q i * (L i x - Λ - ε) = ∑ i, q i * L i x - Λ * ∑ i, q i - ε * ∑ i, q i := by
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl; intro i _; ring
      have e2 : ε * ∑ i, q i = ∑ i, q i * L i x - Λ * ∑ i, q i := div_mul_cancel₀ _ qs.ne'
      rw [e, e2] at this; linarith
    have e : ∑ i, q i / (∑ j, q j) * L i x = (∑ i, q i * L i x) / ∑ i, q i := by
      rw [Finset.sum_div]; apply Finset.sum_congr rfl; intro i _; ring
    rw [e, div_le_iff₀ qs]; exact key

/-- Theorem 79.1(i): at most one more requirement than there are things to choose is needed. -/
theorem narrowest_place {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]
    {r : ℕ} (K : Set E) (hK : K.Nonempty) (hcK : Convex ℝ K) (L : Fin r → E → ℝ)
    (hL : ∀ i, ConcaveOn ℝ K (L i)) (Λ : ℝ) (h : ∀ x ∈ K, ∃ i, L i x ≤ Λ) :
    ∃ (I : Finset (Fin r)) (w : Fin r → ℝ), I.card ≤ Module.finrank ℝ E + 1 ∧
      (∀ i ∈ I, 0 < w i) ∧ (∀ i, i ∉ I → w i = 0) ∧ ∑ i ∈ I, w i = 1 ∧
      ∀ x ∈ K, ∑ i ∈ I, w i * L i x ≤ Λ := by
  classical
  -- a short list that cannot be met
  have short : ∃ J : Finset (Fin r), J.card ≤ Module.finrank ℝ E + 1 ∧ ∀ x ∈ K, ∃ i ∈ J, L i x ≤ Λ := by
    by_contra hcon
    push_neg at hcon
    have hconv : ∀ i ∈ (univ : Finset (Fin r)), Convex ℝ {x ∈ K | Λ < L i x} :=
      fun i _ => (hL i).convex_gt Λ
    have hint := Convex.helly_theorem' (s := (univ : Finset (Fin r)))
      (F := fun i => {x ∈ K | Λ < L i x}) hconv (by
        intro I _ hI
        obtain ⟨x, hx, h2⟩ := hcon I hI
        exact ⟨x, Set.mem_iInter₂.2 fun i hi => ⟨hx, h2 i hi⟩⟩)
    obtain ⟨x, hx⟩ := hint
    have hx' := Set.mem_iInter₂.1 hx
    obtain ⟨y, hy⟩ := hK
    obtain ⟨i0, _⟩ := h y hy
    have hxK : x ∈ K := (hx' i0 (mem_univ _)).1
    obtain ⟨i, hi⟩ := h x hxK
    exact absurd (hx' i (mem_univ _)).2 (not_lt.2 hi)
  obtain ⟨J, hJ, hJx⟩ := short
  let e := J.equivFin
  obtain ⟨w, w0, w1, w2⟩ := weights K hK hcK (fun a : Fin J.card => L (e.symm a))
    (fun a => hL _) Λ (by
      intro x hx
      obtain ⟨i, hi, h2⟩ := hJx x hx
      exact ⟨e ⟨i, hi⟩, by simpa using h2⟩)
  let W : Fin r → ℝ := fun i => if hi : i ∈ J then w (e ⟨i, hi⟩) else 0
  have sumJ : ∀ F : Fin r → ℝ, ∑ i ∈ J, W i * F i = ∑ a, w a * F (e.symm a) := by
    intro F
    rw [← Finset.sum_coe_sort J, ← Equiv.sum_comp e]
    apply Finset.sum_congr rfl
    intro a _
    simp [W]
  have W0 : ∀ i, 0 ≤ W i := by
    intro i; simp only [W]; split_ifs
    · exact w0 _
    · exact le_rfl
  let I : Finset (Fin r) := J.filter (fun i => 0 < W i)
  have cut : ∀ F : Fin r → ℝ, ∑ i ∈ I, W i * F i = ∑ i ∈ J, W i * F i := by
    intro F
    apply Finset.sum_subset (Finset.filter_subset _ _)
    intro i hi hn
    have : W i = 0 := by
      apply le_antisymm _ (W0 i)
      by_contra h2; push_neg at h2
      exact hn (Finset.mem_filter.2 ⟨hi, h2⟩)
    rw [this, zero_mul]
  refine ⟨I, W, (Finset.card_le_card (Finset.filter_subset _ _)).trans hJ,
    fun i hi => (Finset.mem_filter.1 hi).2, ?_, ?_, ?_⟩
  · intro i hi
    by_cases h2 : i ∈ J
    · apply le_antisymm _ (W0 i)
      by_contra h3; push_neg at h3
      exact hi (Finset.mem_filter.2 ⟨h2, h3⟩)
    · simp [W, h2]
  · have := (cut (fun _ => 1)).trans (sumJ (fun _ => 1))
    simp only [mul_one] at this
    rw [this, w1]
  · intro x hx
    rw [cut (fun i => L i x), sumJ (fun i => L i x)]
    exact w2 x hx

/-- the demands of Theorem 79.6 on the net receipt t -/
def Ok (g h ρ δ l t : ℝ) : Prop :=
  l ≤ g + t ∧ 0 ≤ h + t ∧ ρ ≤ h + t + δ / (1 - δ) * (g + t)

/-- Theorem 79.6(i), first claim: more patience never makes a common gain impossible. -/
theorem patience (g h ρ δ δ' l t : ℝ) (hl : 0 ≤ l) (h1 : δ ≤ δ') (h2 : δ' < 1)
    (H : Ok g h ρ δ l t) : Ok g h ρ δ' l t := by
  obtain ⟨a, b, c⟩ := H
  refine ⟨a, b, c.trans ?_⟩
  have h3 : δ / (1 - δ) ≤ δ' / (1 - δ') := by
    rw [div_le_div_iff₀ (by linarith) (by linarith)]; nlinarith
  have := mul_le_mul_of_nonneg_right h3 (hl.trans a)
  linarith

/-- the three demands ask for one total gain -/
theorem ok_iff (g h ρ δ l t : ℝ) (h1 : δ < 1) :
    Ok g h ρ δ l t ↔ max l (max (g - h) ((1 - δ) * (g + ρ - h))) ≤ g + t := by
  unfold Ok
  rw [NWO.keeps_iff g h ρ t δ h1, max_le_iff, max_le_iff]
  constructor
  · rintro ⟨a, b, c⟩; exact ⟨a, by linarith, by linarith⟩
  · rintro ⟨a, b, c⟩; exact ⟨a, by linarith, by linarith⟩

/-- Theorem 79.6(ii): without limits on links, the test, the formula and the rent of each. -/
theorem rents {n : ℕ} (hn : 0 < n) (g h ρ : Fin n → ℝ) (δ : ℝ) (h1 : δ < 1) :
    let a : Fin n → ℝ := fun i => max (g i - h i) ((1 - δ) * (g i + ρ i - h i))
    let Can : ℝ → Prop := fun l => ∃ t : Fin n → ℝ, ∑ i, t i = 0 ∧ ∀ i, Ok (g i) (h i) (ρ i) δ l (t i)
    (∀ l, Can l ↔ ∑ i, max l (a i) ≤ ∑ i, g i) ∧
    (Can 0 → ∃ Λ, 0 ≤ Λ ∧ ∑ i, max Λ (a i) = ∑ i, g i ∧ IsGreatest {l | Can l} Λ ∧
      ∀ t : Fin n → ℝ, ∑ i, t i = 0 → (∀ i, Ok (g i) (h i) (ρ i) δ Λ (t i)) →
        ∀ i, g i + t i = max Λ (a i)) := by
  intro a Can
  have test : ∀ l, Can l ↔ ∑ i, max l (a i) ≤ ∑ i, g i := by
    intro l
    constructor
    · rintro ⟨t, h0, H⟩
      have : ∑ i, max l (a i) ≤ ∑ i, (g i + t i) :=
        Finset.sum_le_sum fun i _ => (ok_iff _ _ _ _ _ _ h1).1 (H i)
      rw [Finset.sum_add_distrib, h0, add_zero] at this; exact this
    · intro H
      let s : ℝ := (∑ i, g i - ∑ i, max l (a i)) / n
      have hnR : (0:ℝ) < n := by exact_mod_cast hn
      have hs : 0 ≤ s := div_nonneg (by linarith) hnR.le
      refine ⟨fun i => max l (a i) - g i + s, ?_, fun i => (ok_iff _ _ _ _ _ _ h1).2 ?_⟩
      · rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
        simp only [Finset.sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
        have : (n:ℝ) * s = ∑ i, g i - ∑ i, max l (a i) := mul_div_cancel₀ _ hnR.ne'
        rw [this]; ring
      · show max l (a i) ≤ g i + (max l (a i) - g i + s)
        linarith
  refine ⟨test, fun h0 => ?_⟩
  rw [test 0] at h0
  let F : ℝ → ℝ := fun l => ∑ i, max l (a i)
  have hF : Continuous F := continuous_finset_sum _ fun i _ => continuous_id.max continuous_const
  let u : ℝ := max 0 (∑ i, g i)
  have hu : ∑ i, g i ≤ F u := by
    have h2 : u ≤ F u := by
      have h3 : u ≤ max u (a ⟨0, hn⟩) := le_max_left _ _
      have h4 : max u (a ⟨0, hn⟩) ≤ ∑ i, max u (a i) :=
        Finset.single_le_sum (f := fun i => max u (a i))
          (fun i _ => (le_max_left 0 _).trans (le_max_left u _)) (mem_univ _)
      exact h3.trans h4
    exact (le_max_right _ _).trans h2
  let S : Set ℝ := Set.Icc 0 u ∩ {l | F l = ∑ i, g i}
  have hS : IsCompact S := isCompact_Icc.inter_right (isClosed_eq hF continuous_const)
  have hSn : S.Nonempty := by
    obtain ⟨x, hx, e⟩ := intermediate_value_Icc (le_max_left 0 (∑ i, g i)) hF.continuousOn ⟨h0, hu⟩
    exact ⟨x, hx, e⟩
  obtain ⟨Λ, ⟨hΛ, e⟩, hgr⟩ := hS.exists_isGreatest hSn
  have e' : ∑ i, max Λ (a i) = ∑ i, g i := e
  refine ⟨Λ, hΛ.1, e', ⟨(test Λ).2 e'.le, ?_⟩, ?_⟩
  · intro l hl
    by_contra hcon
    push_neg at hcon
    have h2 : F l ≤ ∑ i, g i := (test l).1 hl
    have h3 : F Λ ≤ F l := Finset.sum_le_sum fun i _ => max_le_max hcon.le le_rfl
    have hl0 : 0 ≤ l := hΛ.1.trans hcon.le
    have h4 : l ≤ F l := (le_max_left l (a ⟨0, hn⟩)).trans
      (Finset.single_le_sum (f := fun i => max l (a i))
        (fun i _ => hl0.trans (le_max_left _ _)) (mem_univ _))
    have h5 : l ∈ S := ⟨⟨hl0, h4.trans (h2.trans (le_max_right _ _))⟩, le_antisymm h2 (e ▸ h3)⟩
    exact absurd (hgr h5) (not_le.2 hcon)
  · intro t ht H
    have h2 : ∀ i ∈ (univ : Finset (Fin n)), max Λ (a i) ≤ g i + t i :=
      fun i _ => (ok_iff _ _ _ _ _ _ h1).1 (H i)
    have h3 : ∑ i, max Λ (a i) = ∑ i, (g i + t i) := by
      rw [Finset.sum_add_distrib, ht, add_zero, e']
    intro i
    exact ((Finset.sum_eq_sum_iff_of_le h2).1 h3 i (mem_univ i)).symm

/-- Theorem 79.6(iii): nothing can be paid, no cash and no pledge. -/
theorem classical (γ q δ g : ℝ) (hq : 0 < q) :
    γ / q ≤ 0 + 0 + δ / (1 - δ) * (g + 0) ↔ γ ≤ q * (δ / (1 - δ)) * g := by
  rw [div_le_iff₀ hq]
  constructor <;> intro h <;> linarith
end NWO26
#print axioms NWO26.narrowest_place
#print axioms NWO26.patience
#print axioms NWO26.rents
#print axioms NWO26.classical
