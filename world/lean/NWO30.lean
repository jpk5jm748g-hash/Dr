/- Formal proofs: alliances of any kind (79.26), a new tariff (79.34), firm promises (79.12). -/
import Mathlib
import NWO24
import NWO28
open Finset
open NWO6 (net capIn net_sum)
open NWO24 (Box groups_iff)

namespace NWO30
variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- Theorem 79.26(iii): between two tests by sets. -/
theorem between (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (r r' : Finset ι → ℝ) (h : ∀ A, r A ≤ r' A)
    (r0 : r' ∅ = 0) (sup : ∀ X Y, r' X + r' Y ≤ r' (X ∪ Y) + r' (X ∩ Y)) :
    ((∀ A, r' A ≤ capIn c A) → ∃ f, Box c f ∧ ∀ A, r A ≤ ∑ i ∈ A, net f i) ∧
    ((∃ f, Box c f ∧ ∀ A, r A ≤ ∑ i ∈ A, net f i) → ∀ A, r A ≤ capIn c A) := by
  constructor
  · intro H
    obtain ⟨f, hf, h1⟩ := (groups_iff c hc r' r0 sup).2 H
    exact ⟨f, hf, fun A => (h A).trans (h1 A)⟩
  · rintro ⟨f, hf, h1⟩ A
    refine (h1 A).trans ?_
    rw [net_sum]; unfold capIn
    apply Finset.sum_le_sum; intro i _
    apply Finset.sum_le_sum; intro j _
    linarith [(hf j i).2, (hf i j).1]

/-- weights on groups, seen from the payments -/
theorem weigh (y : Finset ι → ℝ) (f : ι → ι → ℝ) :
    ∑ B, y B * ∑ i ∈ B, net f i = ∑ i, ∑ j, f i j *
      ((∑ B ∈ univ.filter (fun B : Finset ι => j ∈ B), y B)
        - ∑ B ∈ univ.filter (fun B : Finset ι => i ∈ B), y B) := by
  set a : ι → ℝ := fun i => ∑ B ∈ univ.filter (fun B : Finset ι => i ∈ B), y B with ha
  have h1 : ∑ B, y B * ∑ i ∈ B, net f i = ∑ i, a i * net f i := by
    have e1 : ∀ B : Finset ι, y B * ∑ i ∈ B, net f i = ∑ i, if i ∈ B then y B * net f i else 0 := by
      intro B; rw [Finset.mul_sum]; simp
    simp only [e1]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    simp only [ha]
    rw [Finset.sum_mul, Finset.sum_filter]
  rw [h1]
  have h2 : ∑ i, a i * net f i = ∑ i, ∑ j, a i * f j i - ∑ i, ∑ j, a i * f i j := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    unfold net
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _; ring
  rw [h2, Finset.sum_comm, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro j _; ring

/-- Theorem 79.26(i), the exact test for demands r of any kind. The integral over the layers of the
capacities into them is written as the sum of c i j (a j - a i)⁺. -/
theorem any_kind (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (r : Finset ι → ℝ) :
    (∃ f, Box c f ∧ ∀ B, r B ≤ ∑ i ∈ B, net f i) ↔
    ∀ y : Finset ι → ℝ, (∀ B, 0 ≤ y B) → ∑ B, y B * r B ≤ ∑ i, ∑ j, c i j *
      max ((∑ B ∈ univ.filter (fun B : Finset ι => j ∈ B), y B)
        - ∑ B ∈ univ.filter (fun B : Finset ι => i ∈ B), y B) 0 := by
  constructor
  · rintro ⟨f, hf, h⟩ y hy
    have h1 : ∑ B, y B * r B ≤ ∑ B, y B * ∑ i ∈ B, net f i :=
      Finset.sum_le_sum fun B _ => mul_le_mul_of_nonneg_left (h B) (hy B)
    rw [weigh] at h1
    refine h1.trans (Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_)
    exact (mul_le_mul_of_nonneg_left (le_max_left _ 0) (hf i j).1).trans
      (mul_le_mul_of_nonneg_right (hf i j).2 (le_max_right _ _))
  · intro H
    let K : Set (ι → ι → ℝ) := Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
    have hK : IsCompact K := isCompact_univ_pi fun i => isCompact_univ_pi fun j => isCompact_Icc
    have hcK : Convex ℝ K := convex_pi fun i _ => convex_pi fun j _ => convex_Icc _ _
    have hne : K.Nonempty := ⟨fun _ _ => 0, fun i _ j _ => ⟨le_rfl, hc i j⟩⟩
    let L : Finset ι → (ι → ι → ℝ) → ℝ := fun B f => ∑ i ∈ B, net f i - r B
    have hcont : ∀ B, ContinuousOn (L B) K := fun B =>
      ((continuous_finset_sum _ fun i _ => NWO6.continuous_net i).sub continuous_const).continuousOn
    obtain ⟨Λ, ⟨f, hf, h1⟩, h2⟩ := NWO28.best K hK hne L hcont
    by_cases hΛ : 0 ≤ Λ
    · exact ⟨f, fun i j => hf i trivial j trivial,
        fun B => by have := h1 B; simp only [L] at this; linarith⟩
    exfalso
    push_neg at hΛ
    have lin : ∀ (x y : ι → ι → ℝ) (a b : ℝ) (i : ι),
        net (a • x + b • y) i = a * net x i + b * net y i := by
      intro x y a b i
      unfold net
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro j _
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
    obtain ⟨w, w0, _, w2⟩ := NWO28.weights_any K hne hcK L (fun B =>
      NWO28.concave_of_affine hcK _ (by
        intro x y a b hab
        simp only [L, lin, Finset.sum_add_distrib, ← Finset.mul_sum]
        have : r B = a * r B + b * r B := by rw [← add_mul, hab, one_mul]
        linarith)) Λ h2
    set a : ι → ℝ := fun i => ∑ B ∈ univ.filter (fun B : Finset ι => i ∈ B), w B with ha
    let f' : ι → ι → ℝ := fun i j => if a i < a j then c i j else 0
    have hf' : f' ∈ K := by
      intro i _ j _
      show 0 ≤ (if a i < a j then c i j else 0) ∧ (if a i < a j then c i j else 0) ≤ c i j
      split_ifs
      · exact ⟨hc i j, le_rfl⟩
      · exact ⟨le_rfl, hc i j⟩
    have h3 := w2 f' hf'
    simp only [L, mul_sub, Finset.sum_sub_distrib] at h3
    rw [weigh] at h3
    have h4 := H w w0
    have h5 : ∑ i, ∑ j, f' i j * (a j - a i) = ∑ i, ∑ j, c i j * max (a j - a i) 0 := by
      apply Finset.sum_congr rfl; intro i _
      apply Finset.sum_congr rfl; intro j _
      show (if a i < a j then c i j else 0) * (a j - a i) = _
      split_ifs with h
      · rw [max_eq_left (by linarith)]
      · rw [max_eq_right (by linarith [not_lt.1 h])]; ring
    have h6 : ∑ i, ∑ j, f' i j * (a j - a i) - ∑ B, w B * r B ≤ Λ := h3
    have h7 : ∑ B, w B * r B ≤ ∑ i, ∑ j, c i j * max (a j - a i) 0 := h4
    linarith

/-- Proposition 79.34(ii): the old bill for the old use, and the true cost for each unit more or
less. x i is the old and best choice under the bill B, y i the choice under the new tariff. -/
theorem new_tariff {n : ℕ} (u : Fin n → ℝ → ℝ) (B : ℝ → ℝ) (c : ℝ) (x y : Fin n → ℝ)
    (hy : ∀ i z, u i z - (B (x i) + c * (z - x i)) ≤ u i (y i) - (B (x i) + c * (y i - x i))) :
    (∀ i, u i (x i) - B (x i) ≤ u i (y i) - (B (x i) + c * (y i - x i))) ∧
    (∀ i, (B (x i) + c * (y i - x i)) - c * y i = B (x i) - c * x i) ∧
    ∀ z : Fin n → ℝ, ∑ i, (u i (z i) - c * z i) ≤ ∑ i, (u i (y i) - c * y i) := by
  refine ⟨fun i => ?_, fun i => by ring, fun z => Finset.sum_le_sum fun i _ => ?_⟩
  · have := hy i (x i)
    rw [sub_self, mul_zero, add_zero] at this
    exact this
  · have := hy i (z i)
    linarith

/-- Proposition 79.34(i): if nobody changes her use, all gains add up to zero. -/
theorem only_moved {n : ℕ} (old new cost : Fin n → ℝ) :
    ∑ i, (old i - new i) + (∑ i, (new i - cost i) - ∑ i, (old i - cost i)) = 0 := by
  simp only [Finset.sum_sub_distrib]; ring

/-- Theorem 79.12(ii): what a promise that holds in every event is worth, whatever a person believes.
The third condition says that the next event is weighed with some probabilities of her own. -/
theorem firm_promise {E : Type} (U : E → ℝ) (δ l : ℝ) (h0 : 0 ≤ δ) (h1 : δ < 1)
    (bounded : ∃ m, ∀ e, m ≤ U e)
    (step : ∀ m, (∀ e, m ≤ U e) → ∀ e, l + δ * m ≤ U e) (need : E → ℝ)
    (horizon : ∀ e, need e ≤ l / (1 - δ)) : ∀ e, need e ≤ U e := by
  have hp : 0 < 1 - δ := by linarith
  intro e
  obtain ⟨m, hm⟩ := bounded
  have hb : BddBelow (Set.range U) := ⟨m, by rintro _ ⟨e, rfl⟩; exact hm e⟩
  haveI : Nonempty E := ⟨e⟩
  have h2 : ∀ e, sInf (Set.range U) ≤ U e := fun e => csInf_le hb ⟨e, rfl⟩
  have h3 : l + δ * sInf (Set.range U) ≤ sInf (Set.range U) :=
    le_csInf (Set.range_nonempty U) (by rintro _ ⟨e, rfl⟩; exact step _ h2 e)
  have h4 : l / (1 - δ) ≤ sInf (Set.range U) := by rw [div_le_iff₀ hp]; linarith
  exact (horizon e).trans (h4.trans (h2 e))
end NWO30
#print axioms NWO30.between
#print axioms NWO30.any_kind
#print axioms NWO30.new_tariff
#print axioms NWO30.only_moved
#print axioms NWO30.firm_promise
