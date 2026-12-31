/- Formal proofs: consequences of the narrowest place. Theorem 79.1 with its value, von Neumann's
   theorem and the theorem of Bondareva and Shapley (79.2), Rawls and Bentham (79.3). -/
import Mathlib
import NWO26
open Finset

namespace NWO28

/-- weights for requirements with any finite list of names -/
theorem weights_any {E R : Type} [AddCommGroup E] [Module ℝ E] [Fintype R] (K : Set E)
    (hK : K.Nonempty) (hcK : Convex ℝ K) (L : R → E → ℝ) (hL : ∀ i, ConcaveOn ℝ K (L i)) (Λ : ℝ)
    (h : ∀ x ∈ K, ∃ i, L i x ≤ Λ) :
    ∃ w : R → ℝ, (∀ i, 0 ≤ w i) ∧ ∑ i, w i = 1 ∧ ∀ x ∈ K, ∑ i, w i * L i x ≤ Λ := by
  let e := Fintype.equivFin R
  obtain ⟨w, w0, w1, w2⟩ := NWO26.weights K hK hcK (fun a => L (e.symm a)) (fun a => hL _) Λ (by
    intro x hx
    obtain ⟨i, hi⟩ := h x hx
    exact ⟨e i, by simpa using hi⟩)
  refine ⟨fun i => w (e i), fun i => w0 _, ?_, fun x hx => ?_⟩
  · rw [Equiv.sum_comp e w]; exact w1
  · have := w2 x hx
    rw [← Equiv.sum_comp e] at this
    simpa using this

/-- the best that can be secured for all requirements at once is reached -/
theorem best {E R : Type} [TopologicalSpace E] [Fintype R] [Nonempty R] (K : Set E)
    (hK : IsCompact K) (hne : K.Nonempty) (L : R → E → ℝ) (hc : ∀ i, ContinuousOn (L i) K) :
    ∃ Λ : ℝ, (∃ x ∈ K, ∀ i, Λ ≤ L i x) ∧ ∀ x ∈ K, ∃ i, L i x ≤ Λ := by
  have hu : (univ : Finset R).Nonempty := univ_nonempty
  have hm : ContinuousOn (fun x => univ.inf' hu (fun i => L i x)) K :=
    ContinuousOn.finset_inf'_apply hu (fun i _ => hc i)
  obtain ⟨x0, hx0, hmax⟩ := hK.exists_isMaxOn hne hm
  refine ⟨univ.inf' hu (fun i => L i x0), ⟨x0, hx0, fun i => Finset.inf'_le _ (mem_univ i)⟩, ?_⟩
  intro x hx
  obtain ⟨i, _, hi⟩ := Finset.exists_mem_eq_inf' hu (fun i => L i x)
  exact ⟨i, by rw [← hi]; exact hmax hx⟩

theorem concave_of_affine {E : Type} [AddCommGroup E] [Module ℝ E] {K : Set E} (hK : Convex ℝ K)
    (f : E → ℝ) (hf : ∀ x y : E, ∀ a b : ℝ, a + b = 1 → f (a • x + b • y) = a * f x + b * f y) :
    ConcaveOn ℝ K f :=
  ⟨hK, fun x _ y _ a b _ _ hab => by
    simp only [smul_eq_mul]; rw [hf x y a b hab]⟩

/-- Theorem 79.1 for finitely many requirements: the value Λ is reached, a list of at most
dim + 1 requirements with positive weights holds it, no weights give less, and what is best meets
every requirement that has a weight exactly; easing moves Λ by at most its price. -/
theorem narrowest {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E]
    {r : ℕ} (hr : 0 < r) (K : Set E) (hK : IsCompact K) (hne : K.Nonempty) (hcK : Convex ℝ K)
    (L : Fin r → E → ℝ) (hL : ∀ i, ConcaveOn ℝ K (L i)) (hc : ∀ i, ContinuousOn (L i) K) :
    ∃ (Λ : ℝ) (I : Finset (Fin r)) (w : Fin r → ℝ), (∃ x ∈ K, ∀ i, Λ ≤ L i x) ∧
      (∀ x ∈ K, ∃ i, L i x ≤ Λ) ∧ I.card ≤ Module.finrank ℝ E + 1 ∧ (∀ i ∈ I, 0 < w i) ∧
      ∑ i ∈ I, w i = 1 ∧ (∀ x ∈ K, ∑ i ∈ I, w i * L i x ≤ Λ) ∧
      (∀ v : Fin r → ℝ, (∀ i, 0 ≤ v i) → ∑ i, v i = 1 → ∃ x ∈ K, Λ ≤ ∑ i, v i * L i x) ∧
      (∀ x ∈ K, (∀ i, Λ ≤ L i x) → ∀ i ∈ I, L i x = Λ) ∧
      ∀ ε : Fin r → ℝ, ∀ x ∈ K, ∃ i, L i x + ε i ≤ Λ + ∑ i ∈ I, w i * ε i := by
  haveI : Nonempty (Fin r) := ⟨⟨0, hr⟩⟩
  obtain ⟨Λ, ⟨x0, hx0, h0⟩, h1⟩ := best K hK hne L hc
  obtain ⟨I, w, hI, hw, _, hs, hb⟩ := NWO26.narrowest_place K hne hcK L hL Λ h1
  refine ⟨Λ, I, w, ⟨x0, hx0, h0⟩, h1, hI, hw, hs, hb, ?_, ?_, ?_⟩
  · intro v v0 v1
    refine ⟨x0, hx0, ?_⟩
    calc Λ = ∑ i, v i * Λ := by rw [← Finset.sum_mul, v1, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h0 i) (v0 i)
  · intro x hx hall i hi
    apply le_antisymm _ (hall i)
    by_contra hcon
    push_neg at hcon
    have : ∑ j ∈ I, w j * Λ < ∑ j ∈ I, w j * L j x :=
      Finset.sum_lt_sum (fun j hj => mul_le_mul_of_nonneg_left (hall j) (hw j hj).le)
        ⟨i, hi, mul_lt_mul_of_pos_left hcon (hw i hi)⟩
    rw [← Finset.sum_mul, hs, one_mul] at this
    linarith [hb x hx]
  · intro ε x hx
    by_contra hcon
    push_neg at hcon
    have hIn : I.Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]; rintro rfl; simp at hs
    have : ∑ j ∈ I, w j * (Λ + ∑ i ∈ I, w i * ε i) < ∑ j ∈ I, w j * (L j x + ε j) :=
      Finset.sum_lt_sum_of_nonempty hIn fun j hj => mul_lt_mul_of_pos_left (hcon j) (hw j hj)
    rw [← Finset.sum_mul, hs, one_mul] at this
    simp only [mul_add, Finset.sum_add_distrib] at this
    linarith [hb x hx]

/-- Theorem 79.2(iii), von Neumann: one side can secure by a lot over its plans exactly what the
other side can limit it to by a lot. -/
theorem lots {k r : ℕ} (hk : 0 < k) (hr : 0 < r) (A : Fin k → Fin r → ℝ) :
    ∃ (v : ℝ) (p : Fin k → ℝ) (q : Fin r → ℝ), (∀ i, 0 ≤ p i) ∧ ∑ i, p i = 1 ∧ (∀ j, 0 ≤ q j) ∧
      ∑ j, q j = 1 ∧ (∀ j, v ≤ ∑ i, p i * A i j) ∧ ∀ i, ∑ j, q j * A i j ≤ v := by
  haveI : Nonempty (Fin r) := ⟨⟨0, hr⟩⟩
  let K : Set (Fin k → ℝ) := stdSimplex ℝ (Fin k)
  have hcK : Convex ℝ K := convex_stdSimplex ℝ (Fin k)
  have unit : ∀ i, (Pi.single i 1 : Fin k → ℝ) ∈ K := by
    intro i
    refine ⟨fun j => ?_, by simp⟩
    rw [Pi.single_apply]; split_ifs <;> norm_num
  let L : Fin r → (Fin k → ℝ) → ℝ := fun j p => ∑ i, p i * A i j
  have hcont : ∀ j, ContinuousOn (L j) K := fun j =>
    (continuous_finset_sum _ fun i _ => (continuous_apply i).mul continuous_const).continuousOn
  obtain ⟨v, ⟨p, hp, h1⟩, h2⟩ := best K (isCompact_stdSimplex (Fin k)) ⟨_, unit ⟨0, hk⟩⟩ L hcont
  obtain ⟨q, q0, q1, q2⟩ := weights_any K ⟨_, unit ⟨0, hk⟩⟩ hcK L (fun j =>
    concave_of_affine hcK _ (by
      intro x y a b _
      simp only [L, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.mul_sum,
        ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro i _; ring)) v h2
  refine ⟨v, p, q, hp.1, hp.2, q0, q1, h1, fun i => ?_⟩
  have := q2 _ (unit i)
  simpa [L, Pi.single_apply] using this

/-- Theorem 79.2(v), Bondareva and Shapley: shares that no group would leave. -/
theorem shares {n : ℕ} (hn : 0 < n) (V : ℝ) (hV : 0 ≤ V) (v : Finset (Fin n) → ℝ) :
    (∃ k : Fin n → ℝ, (∀ i, 0 ≤ k i) ∧ ∑ i, k i = V ∧ ∀ A, v A ≤ ∑ i ∈ A, k i) ↔
    ∀ w : Finset (Fin n) → ℝ, (∀ A, 0 ≤ w A) →
      (∀ i, ∑ A ∈ univ.filter (fun A : Finset (Fin n) => i ∈ A), w A ≤ 1) → ∑ A, w A * v A ≤ V := by
  classical
  have swap : ∀ (w : Finset (Fin n) → ℝ) (k : Fin n → ℝ), ∑ A, w A * ∑ i ∈ A, k i
      = ∑ i, k i * ∑ A ∈ univ.filter (fun A : Finset (Fin n) => i ∈ A), w A := by
    intro w k
    have e1 : ∀ A : Finset (Fin n), w A * ∑ i ∈ A, k i = ∑ i, if i ∈ A then w A * k i else 0 := by
      intro A; rw [Finset.mul_sum]; simp
    simp only [e1]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.mul_sum, Finset.sum_filter]
    apply Finset.sum_congr rfl
    intro A _
    split_ifs <;> ring
  constructor
  · rintro ⟨k, k0, ks, hk⟩ w w0 hw
    calc ∑ A, w A * v A ≤ ∑ A, w A * ∑ i ∈ A, k i :=
          Finset.sum_le_sum fun A _ => mul_le_mul_of_nonneg_left (hk A) (w0 A)
      _ = ∑ i, k i * ∑ A ∈ univ.filter (fun A : Finset (Fin n) => i ∈ A), w A := swap w k
      _ ≤ ∑ i, k i * 1 := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hw i) (k0 i)
      _ = V := by simp [ks]
  · intro H
    let K : Set (Fin n → ℝ) := {k | (∀ i, 0 ≤ k i) ∧ ∑ i, k i = V}
    have hcK : Convex ℝ K := by
      rintro x ⟨x0, xs⟩ y ⟨y0, ys⟩ a b ha hb hab
      refine ⟨fun i => ?_, ?_⟩
      · simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
        exact add_nonneg (mul_nonneg ha (x0 i)) (mul_nonneg hb (y0 i))
      · simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_add_distrib,
          ← Finset.mul_sum, xs, ys]
        rw [← add_mul, hab, one_mul]
    have hsub : K ⊆ Set.pi Set.univ (fun _ => Set.Icc 0 V) := by
      rintro x ⟨x0, xs⟩ i _
      exact ⟨x0 i, xs ▸ Finset.single_le_sum (fun j _ => x0 j) (mem_univ i)⟩
    have hcl : IsClosed K := by
      have : K = (⋂ i, {k : Fin n → ℝ | 0 ≤ k i}) ∩ {k | ∑ i, k i = V} := by
        ext x; simp [K]
      rw [this]
      exact (isClosed_iInter fun i => isClosed_le continuous_const (continuous_apply i)).inter
        (isClosed_eq (continuous_finset_sum _ fun i _ => continuous_apply i) continuous_const)
    have hK : IsCompact K :=
      (isCompact_univ_pi fun _ => isCompact_Icc).of_isClosed_subset hcl hsub
    have unit : ∀ i, (fun j => if j = i then V else 0) ∈ K := by
      intro i
      refine ⟨fun j => ?_, by simp⟩
      simp only; split_ifs
      · exact hV
      · exact le_rfl
    let L : Finset (Fin n) → (Fin n → ℝ) → ℝ := fun A k => ∑ i ∈ A, k i - v A
    have hcont : ∀ A, ContinuousOn (L A) K := fun A =>
      ((continuous_finset_sum _ fun i _ => continuous_apply i).sub continuous_const).continuousOn
    obtain ⟨Λ, ⟨k, hk, h1⟩, h2⟩ := best K hK ⟨_, unit ⟨0, hn⟩⟩ L hcont
    by_cases hΛ : 0 ≤ Λ
    · exact ⟨k, hk.1, hk.2, fun A => by have := h1 A; simp only [L] at this; linarith⟩
    exfalso
    push_neg at hΛ
    obtain ⟨w, w0, _, w2⟩ := weights_any K ⟨_, unit ⟨0, hn⟩⟩ hcK L (fun A =>
      concave_of_affine hcK _ (by
        intro x y a b hab
        simp only [L, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_add_distrib,
          ← Finset.mul_sum]
        have : v A = a * v A + b * v A := by rw [← add_mul, hab, one_mul]
        linarith)) Λ h2
    let κ : Fin n → ℝ := fun i => ∑ A ∈ univ.filter (fun A : Finset (Fin n) => i ∈ A), w A
    have κ0 : ∀ i, 0 ≤ κ i := fun i => Finset.sum_nonneg fun A _ => w0 A
    have key : ∀ i, V * κ i < ∑ A, w A * v A := by
      intro i
      have h3 := w2 _ (unit i)
      simp only [L, mul_sub, Finset.sum_sub_distrib] at h3
      rw [swap w (fun j => if j = i then V else 0)] at h3
      simp only [ite_mul, zero_mul, Finset.sum_ite_eq', mem_univ, if_true] at h3
      show V * ∑ A ∈ univ.filter (fun A : Finset (Fin n) => i ∈ A), w A < _
      linarith
    obtain ⟨m, _, hm⟩ := Finset.exists_max_image univ κ ⟨⟨0, hn⟩, mem_univ _⟩
    have scale : ∀ t : ℝ, 0 ≤ t → (∀ i, t * κ i ≤ 1) → t * ∑ A, w A * v A ≤ V := by
      intro t ht hi
      have := H (fun A => t * w A) (fun A => mul_nonneg ht (w0 A)) (fun i => by
        rw [← Finset.mul_sum]; exact hi i)
      rw [Finset.mul_sum]
      calc _ = ∑ A, t * w A * v A := by apply Finset.sum_congr rfl; intro A _; ring
        _ ≤ V := this
    have hpos : 0 < ∑ A, w A * v A := lt_of_le_of_lt (mul_nonneg hV (κ0 m)) (key m)
    rcases eq_or_lt_of_le (κ0 m) with h4 | h4
    · have h5 := scale ((V + 1) / ∑ A, w A * v A) (div_nonneg (by linarith) hpos.le) (by
        intro i
        have : κ i = 0 := le_antisymm (h4 ▸ hm i (mem_univ i)) (κ0 i)
        rw [this, mul_zero]; exact zero_le_one)
      rw [div_mul_cancel₀ _ hpos.ne'] at h5
      linarith
    · have h5 := scale (1 / κ m) (by positivity) (by
        intro i
        rw [one_div, inv_mul_le_iff₀ h4, mul_one]; exact hm i (mem_univ i))
      rw [one_div, inv_mul_le_iff₀ h4] at h5
      have := key m
      linarith

/-- Theorem 79.3(i), (ii) and the bound in (iii): whoever is best for the worst off is best for a
weighted sum, whoever has more has the weight zero, a gift counts with the weight, and the sum
bounds the worst off. K contains the mean positions that can be reached. -/
theorem rawls_bentham {n : ℕ} (hn : 0 < n) (K : Set (Fin n → ℝ)) (hK : IsCompact K)
    (hne : K.Nonempty) (hcK : Convex ℝ K) :
    ∃ (Λ : ℝ) (w : Fin n → ℝ), (∃ x ∈ K, ∀ i, Λ ≤ x i) ∧ (∀ x ∈ K, ∃ i, x i ≤ Λ) ∧
      (∀ i, 0 ≤ w i) ∧ ∑ i, w i = 1 ∧ (∀ x ∈ K, ∑ i, w i * x i ≤ Λ) ∧
      (∀ u : Fin n → ℝ, (∀ i, 0 ≤ u i) → ∑ i, u i = 1 → ∃ x ∈ K, Λ ≤ ∑ i, u i * x i) ∧
      (∀ x ∈ K, (∀ i, Λ ≤ x i) → ∑ i, w i * x i = Λ ∧ ∀ i, Λ < x i → w i = 0) ∧
      (∀ ε : Fin n → ℝ, ∀ x ∈ K, ∃ i, x i + ε i ≤ Λ + ∑ i, w i * ε i) ∧
      ∃ x ∈ K, n * Λ ≤ ∑ i, x i := by
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  obtain ⟨Λ, ⟨x0, hx0, h0⟩, h1⟩ := best K hK hne (fun i x => x i)
    (fun i => (continuous_apply i).continuousOn)
  obtain ⟨w, w0, w1, w2⟩ := weights_any K hne hcK (fun i (x : Fin n → ℝ) => x i)
    (fun i => concave_of_affine hcK _ (by
      intro x y a b _; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul])) Λ h1
  have low : ∀ u : Fin n → ℝ, (∀ i, 0 ≤ u i) → ∑ i, u i = 1 → ∀ x : Fin n → ℝ, (∀ i, Λ ≤ x i) →
      Λ ≤ ∑ i, u i * x i := by
    intro u u0 u1 x hx
    calc Λ = ∑ i, u i * Λ := by rw [← Finset.sum_mul, u1, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hx i) (u0 i)
  refine ⟨Λ, w, ⟨x0, hx0, h0⟩, h1, w0, w1, w2, fun u u0 u1 => ⟨x0, hx0, low u u0 u1 x0 h0⟩, ?_, ?_,
    x0, hx0, ?_⟩
  · intro x hx hall
    refine ⟨le_antisymm (w2 x hx) (low w w0 w1 x hall), fun i hi => ?_⟩
    by_contra hcon
    have hwi : 0 < w i := lt_of_le_of_ne (w0 i) (Ne.symm hcon)
    have : ∑ j, w j * Λ < ∑ j, w j * x j :=
      Finset.sum_lt_sum (fun j _ => mul_le_mul_of_nonneg_left (hall j) (w0 j))
        ⟨i, mem_univ i, mul_lt_mul_of_pos_left hi hwi⟩
    rw [← Finset.sum_mul, w1, one_mul] at this
    linarith [w2 x hx]
  · intro ε x hx
    by_contra hcon
    push_neg at hcon
    have h3 : ∑ j, w j * (Λ + ∑ i, w i * ε i) < ∑ j, w j * (x j + ε j) := by
      have hex : ∃ j ∈ (univ : Finset (Fin n)), 0 < w j := by
        by_contra hno
        push_neg at hno
        have : ∑ j, w j ≤ 0 := Finset.sum_nonpos hno
        linarith
      obtain ⟨j, hj, hwj⟩ := hex
      exact Finset.sum_lt_sum (fun j _ => mul_le_mul_of_nonneg_left (hcon j).le (w0 j))
        ⟨j, hj, mul_lt_mul_of_pos_left (hcon j) hwj⟩
    rw [← Finset.sum_mul, w1, one_mul] at h3
    simp only [mul_add, Finset.sum_add_distrib] at h3
    linarith [w2 x hx]
  · calc (n:ℝ) * Λ = ∑ _i : Fin n, Λ := by simp
      _ ≤ _ := Finset.sum_le_sum fun i _ => h0 i
end NWO28
#print axioms NWO28.narrowest
#print axioms NWO28.lots
#print axioms NWO28.shares
#print axioms NWO28.rawls_bentham
