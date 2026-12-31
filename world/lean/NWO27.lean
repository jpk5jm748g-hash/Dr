/- Formal proofs: time, chance and change (Theorem 79.9(i)) for every finite tree of events. -/
import Mathlib
import NWO6
open Finset
open NWO6 (net capIn net_sum payments_iff entry)

namespace NWO27
variable {ι E : Type} [Fintype ι] [DecidableEq ι] [Fintype E] [DecidableEq E]

/-- the pair of a person and the event before -/
def up (par : E → Option E) (x : ι × E) : Option (ι × E) := (par x.2).map (fun p => (x.1, p))

/-- the persons of the group A in the event e -/
def at_ (A : Finset (ι × E)) (e : E) : Finset ι := univ.filter (fun i => (i, e) ∈ A)

theorem sum_events (A : Finset (ι × E)) (F : ι × E → ℝ) :
    ∑ x ∈ A, F x = ∑ e, ∑ i ∈ at_ A e, F (i, e) := by
  have h1 : ∑ x ∈ A, F x = ∑ x, if x ∈ A then F x else 0 := by simp
  rw [h1, Fintype.sum_prod_type_right]
  apply Finset.sum_congr rfl
  intro e _
  unfold at_
  rw [Finset.sum_filter]

/-- every depth-bounded recursion over the later events has a solution, above every
list that satisfies the recursion with ≤ -/
theorem worth (par : E → Option E) (depth : E → ℕ) (hd : ∀ e p, par e = some p → depth e = depth p + 1)
    (a Q : ι × E → ℝ) (hQ : ∀ x, Q x ≤ a x + ∑ y ∈ univ.filter (fun y => up par y = some x), Q y) :
    ∃ P : ι × E → ℝ, (∀ x, P x = a x + ∑ y ∈ univ.filter (fun y => up par y = some x), P y) ∧
      ∀ x, Q x ≤ P x := by
  let V : ℕ → ι × E → ℝ := fun n => Nat.rec (fun _ => 0)
    (fun _ v x => a x + ∑ y ∈ univ.filter (fun y => up par y = some x), v y) n
  have V1 : ∀ n x, V (n + 1) x = a x + ∑ y ∈ univ.filter (fun y => up par y = some x), V n y :=
    fun _ _ => rfl
  have hup : ∀ x y : ι × E, up par y = some x → depth y.2 = depth x.2 + 1 := by
    intro x y h
    unfold up at h
    rw [Option.map_eq_some'] at h
    obtain ⟨p, hp, h2⟩ := h
    rw [← h2]; exact hd _ _ hp
  obtain ⟨D, hD⟩ : ∃ D, ∀ e, depth e < D + 1 :=
    ⟨∑ e, depth e, fun e => Nat.lt_succ_of_le
      (Finset.single_le_sum (f := depth) (fun _ _ => Nat.zero_le _) (mem_univ e))⟩
  have stable : ∀ n x, D < n + depth x.2 → V (n + 1) x = V n x := by
    intro n
    induction n with
    | zero => intro x h; have := hD x.2; omega
    | succ m ih =>
      intro x h
      rw [V1 (m + 1) x, V1 m x]
      congr 1
      apply Finset.sum_congr rfl
      intro y hy
      have := hup x y (mem_filter.1 hy).2
      exact ih y (by omega)
  have above : ∀ n x, D < n + depth x.2 → Q x ≤ V n x := by
    intro n
    induction n with
    | zero => intro x h; have := hD x.2; omega
    | succ m ih =>
      intro x h
      rw [V1]
      refine (hQ x).trans (add_le_add_left (Finset.sum_le_sum fun y hy => ?_) _)
      have := hup x y (mem_filter.1 hy).2
      exact ih y (by omega)
  refine ⟨V (D + 1), fun x => ?_, fun x => above (D + 1) x (by omega)⟩
  have h := stable (D + 1) x (by omega)
  rw [V1 (D + 1) x] at h
  exact h.symm

/-- the links between purses (inl) and promises (inr) -/
def cap (par : E → Option E) (β : E → ℝ) (c : E → ι → ι → ℝ) (M : ℝ) :
    (ι × E) ⊕ (ι × E) → (ι × E) ⊕ (ι × E) → ℝ
  | Sum.inl x, Sum.inl y => if x.2 = y.2 then β x.2 * c x.2 x.1 y.1 else 0
  | Sum.inl x, Sum.inr y => if x = y then M else 0
  | Sum.inr x, Sum.inr y => if up par x = some y then M else 0
  | Sum.inr _, Sum.inl _ => 0

def need (par : E → Option E) (β : E → ℝ) (g k d : ι × E → ℝ) : (ι × E) ⊕ (ι × E) → ℝ
  | Sum.inl x => -(β x.2 * k x)
  | Sum.inr x => β x.2 * d x - ∑ y ∈ univ.filter (fun y => up par y = some x), β y.2 * d y
      - β x.2 * (g x - k x)

/-- Theorem 79.9(i) for finite trees. β e is probability times discount, `P x` is β(e) U_i(e), the
present value of all that person i receives from the event e on. Payments within the limits meet all
demands if and only if, for every group T that contains with a person in an event also the
same person in all later ones, and every A that contains T, the promises at the entry are covered. -/
theorem time_and_chance (par : E → Option E) (depth : E → ℕ)
    (hd : ∀ e p, par e = some p → depth e = depth p + 1) (β : E → ℝ) (hβ : ∀ e, 0 < β e)
    (c : E → ι → ι → ℝ) (hc : ∀ e i j, 0 ≤ c e i j) (g k d : ι × E → ℝ) :
    (∃ f : E → ι → ι → ℝ, (∀ e i j, 0 ≤ f e i j ∧ f e i j ≤ c e i j) ∧
      ∃ P : ι × E → ℝ,
        (∀ x, P x = β x.2 * (g x + net (f x.2) x.1)
          + ∑ y ∈ univ.filter (fun y => up par y = some x), P y) ∧
        ∀ x, -k x ≤ net (f x.2) x.1 ∧ β x.2 * d x ≤ P x) ↔
    ∀ A T : Finset (ι × E), T ⊆ A → (∀ x p, up par x = some p → p ∈ T → x ∈ T) →
      ∑ x ∈ T.filter (fun x => ∀ p ∈ T, up par x ≠ some p), β x.2 * d x
        ≤ ∑ x ∈ T, β x.2 * g x + ∑ x ∈ A \ T, β x.2 * k x
          + ∑ e, β e * capIn (c e) (at_ A e) := by
  classical
  constructor
  · rintro ⟨f, hf, P, hP, hd'⟩ A T hTA hcl
    have h1 : ∑ x ∈ T.filter (fun x => ∀ p ∈ T, up par x ≠ some p), β x.2 * d x
        ≤ ∑ x ∈ T.filter (fun x => ∀ p ∈ T, up par x ≠ some p), P x :=
      Finset.sum_le_sum fun x _ => (hd' x).2
    rw [← entry (up par) P T hcl] at h1
    have h2 : ∑ x ∈ T, (P x - ∑ y ∈ univ.filter (fun y => up par y = some x), P y)
        = ∑ x ∈ T, β x.2 * g x + ∑ x ∈ T, β x.2 * net (f x.2) x.1 := by
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro x _
      have := hP x
      linarith
    have h3 := Finset.sum_sdiff (f := fun x : ι × E => β x.2 * net (f x.2) x.1) hTA
    have h4 : -∑ x ∈ A \ T, β x.2 * k x ≤ ∑ x ∈ A \ T, β x.2 * net (f x.2) x.1 := by
      rw [← Finset.sum_neg_distrib]
      apply Finset.sum_le_sum
      intro x _
      have := mul_le_mul_of_nonneg_left (hd' x).1 (hβ x.2).le
      linarith
    have h5 : ∑ x ∈ A, β x.2 * net (f x.2) x.1 ≤ ∑ e, β e * capIn (c e) (at_ A e) := by
      rw [sum_events]
      apply Finset.sum_le_sum
      intro e _
      show ∑ i ∈ at_ A e, β e * net (f e) i ≤ _
      rw [← Finset.mul_sum]
      apply mul_le_mul_of_nonneg_left _ (hβ e).le
      rw [net_sum]; unfold capIn
      apply Finset.sum_le_sum; intro i _
      apply Finset.sum_le_sum; intro j _
      linarith [(hf e j i).2, (hf e i j).1]
    linarith
  · intro H
    set q := need par β g k d with hq
    set M : ℝ := ∑ a, |q a| with hM
    have hM0 : 0 ≤ M := Finset.sum_nonneg fun _ _ => abs_nonneg _
    set C := cap par β c M with hC
    have hC0 : ∀ a b, 0 ≤ C a b := by
      rintro (x | x) (y | y) <;> simp only [hC, cap]
      · split_ifs
        · exact mul_nonneg (hβ _).le (hc _ _ _)
        · exact le_rfl
      · split_ifs
        · exact hM0
        · exact le_rfl
      · exact le_rfl
      · split_ifs
        · exact hM0
        · exact le_rfl
    have cuts : ∀ S : Finset ((ι × E) ⊕ (ι × E)), ∑ a ∈ S, q a ≤ capIn C S := by
      intro S
      have big : ∀ a ∈ S, ∀ b, b ∉ S → C b a = M → ∑ a ∈ S, q a ≤ capIn C S := by
        intro a ha b hb hab
        have h1 : ∑ a ∈ S, q a ≤ M :=
          (Finset.sum_le_sum fun a _ => le_abs_self (q a)).trans
            (Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ S) fun _ _ _ => abs_nonneg _)
        have h2 : C b a ≤ ∑ j ∈ univ.filter (fun j => j ∉ S), C j a :=
          Finset.single_le_sum (f := fun j => C j a) (fun j _ => hC0 j a) (by simp [hb])
        have h3 : ∑ j ∈ univ.filter (fun j => j ∉ S), C j a ≤ capIn C S :=
          Finset.single_le_sum (f := fun i => ∑ j ∈ univ.filter (fun j => j ∉ S), C j i)
            (fun i _ => Finset.sum_nonneg fun j _ => hC0 j i) ha
        linarith
      let A : Finset (ι × E) := univ.filter (fun x => Sum.inl x ∈ S)
      let T : Finset (ι × E) := univ.filter (fun x => Sum.inr x ∈ S)
      have memA : ∀ x, x ∈ A ↔ Sum.inl x ∈ S := by intro x; simp [A]
      have memT : ∀ x, x ∈ T ↔ Sum.inr x ∈ S := by intro x; simp [T]
      by_cases h1 : T ⊆ A
      swap
      · rw [Finset.not_subset] at h1
        obtain ⟨x, hx, hx'⟩ := h1
        rw [memT] at hx; rw [memA] at hx'
        exact big _ hx _ hx' (by simp [hC, cap])
      by_cases h2 : ∀ x p, up par x = some p → p ∈ T → x ∈ T
      swap
      · push_neg at h2
        obtain ⟨x, p, h3, h4, h5⟩ := h2
        rw [memT] at h4 h5
        exact big _ h4 _ h5 (by simp [hC, cap, h3])
      have h3 := H A T h1 h2
      rw [← entry (up par) (fun x => β x.2 * d x) T h2] at h3
      have split : ∀ F : (ι × E) ⊕ (ι × E) → ℝ,
          ∑ a ∈ S, F a = ∑ x ∈ A, F (Sum.inl x) + ∑ x ∈ T, F (Sum.inr x) := by
        intro F
        have e0 : ∑ a ∈ S, F a = ∑ a, if a ∈ S then F a else 0 := by simp
        rw [e0, Fintype.sum_sum_type]
        simp only [A, T, Finset.sum_filter]
      have h4 : ∑ a ∈ S, q a = ∑ x ∈ T, (β x.2 * d x
          - ∑ y ∈ univ.filter (fun y => up par y = some x), β y.2 * d y)
          - ∑ x ∈ T, β x.2 * g x - ∑ x ∈ A \ T, β x.2 * k x := by
        rw [split]
        have e1 := Finset.sum_sdiff (f := fun x : ι × E => β x.2 * k x) h1
        have e2 : ∑ x ∈ A, q (Sum.inl x) = -∑ x ∈ A, β x.2 * k x := by
          rw [← Finset.sum_neg_distrib]; rfl
        have e3 : ∑ x ∈ T, q (Sum.inr x) = ∑ x ∈ T, (β x.2 * d x
            - ∑ y ∈ univ.filter (fun y => up par y = some x), β y.2 * d y)
            - ∑ x ∈ T, β x.2 * g x + ∑ x ∈ T, β x.2 * k x := by
          rw [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
          apply Finset.sum_congr rfl
          intro x _
          show β x.2 * d x - ∑ y ∈ univ.filter (fun y => up par y = some x), β y.2 * d y
            - β x.2 * (g x - k x) = _
          ring
        rw [e2, e3]; linarith
      have h5 : ∑ e, β e * capIn (c e) (at_ A e) ≤ capIn C S := by
        have e1 : capIn C S = ∑ x ∈ A, ∑ j ∈ univ.filter (fun j => j ∉ S), C j (Sum.inl x)
            + ∑ x ∈ T, ∑ j ∈ univ.filter (fun j => j ∉ S), C j (Sum.inr x) := by
          unfold capIn; exact split _
        have e2 : 0 ≤ ∑ x ∈ T, ∑ j ∈ univ.filter (fun j => j ∉ S), C j (Sum.inr x) :=
          Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => hC0 _ _
        have e3 : ∑ e, β e * capIn (c e) (at_ A e)
            ≤ ∑ x ∈ A, ∑ j ∈ univ.filter (fun j => j ∉ S), C j (Sum.inl x) := by
          rw [sum_events]
          apply Finset.sum_le_sum
          intro e _
          unfold capIn
          rw [Finset.mul_sum]
          apply Finset.sum_le_sum
          intro i _
          rw [Finset.mul_sum]
          have inj : Function.Injective (fun j : ι => (Sum.inl (j, e) : (ι × E) ⊕ (ι × E))) := by
            intro a b hab
            have := Sum.inl.inj hab
            exact (Prod.mk.inj this).1
          have e4 : ∑ j ∈ univ.filter (fun j => j ∉ at_ A e), β e * c e j i
              = ∑ a ∈ (univ.filter (fun j => j ∉ at_ A e)).image
                  (fun j : ι => (Sum.inl (j, e) : (ι × E) ⊕ (ι × E))), C a (Sum.inl (i, e)) := by
            rw [Finset.sum_image (fun a _ b _ hab => inj hab)]
            apply Finset.sum_congr rfl
            intro j _
            simp [hC, cap]
          rw [e4]
          apply Finset.sum_le_sum_of_subset_of_nonneg
          · intro a ha
            rw [Finset.mem_image] at ha
            obtain ⟨j, hj, rfl⟩ := ha
            have hj' := (mem_filter.1 hj).2
            simp only [mem_filter, mem_univ, true_and]
            intro hS
            exact hj' (by simp only [at_, mem_filter, mem_univ, true_and]; exact (memA _).2 hS)
          · intro _ _ _; exact hC0 _ _
        linarith
      rw [h4]; linarith
    obtain ⟨F, hF, hneed⟩ := (payments_iff C hC0 q).2 cuts
    have z : ∀ a b, C a b = 0 → F a b = 0 := fun a b h =>
      le_antisymm (h ▸ (hF a b).2) (hF a b).1
    let f : E → ι → ι → ℝ := fun e i j => F (Sum.inl (i, e)) (Sum.inl (j, e)) / β e
    let w : ι × E → ℝ := fun x => F (Sum.inl x) (Sum.inr x)
    let X : ι × E → ℝ := fun x => ∑ y, F (Sum.inr x) (Sum.inr y)
    have w0 : ∀ x, 0 ≤ w x := fun x => (hF _ _).1
    have X0 : ∀ x, 0 ≤ X x := fun x => Finset.sum_nonneg fun _ _ => (hF _ _).1
    have purse : ∀ x : ι × E, net F (Sum.inl x) = β x.2 * net (f x.2) x.1 - w x := by
      rintro ⟨i, e⟩
      have p1 : ∑ y : ι × E, (F (Sum.inr y) (Sum.inl (i, e)) - F (Sum.inl (i, e)) (Sum.inr y))
          = -w (i, e) := by
        rw [Finset.sum_eq_single (i, e)]
        · rw [z (Sum.inr (i, e)) (Sum.inl (i, e)) rfl]; simp only [w]; ring
        · intro y _ hy
          rw [z (Sum.inr y) (Sum.inl (i, e)) rfl,
            z (Sum.inl (i, e)) (Sum.inr y) (by simp [hC, cap, Ne.symm hy])]; ring
        · intro h; exact absurd (mem_univ _) h
      have p2 : ∑ y : ι × E, (F (Sum.inl y) (Sum.inl (i, e)) - F (Sum.inl (i, e)) (Sum.inl y))
          = β e * net (f e) i := by
        rw [Fintype.sum_prod_type]
        unfold net
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j _
        rw [Finset.sum_eq_single e]
        · simp only [f]
          have := (hβ e).ne'
          field_simp
        · intro e' _ he
          rw [z (Sum.inl (j, e')) (Sum.inl (i, e)) (by simp [hC, cap, he]),
            z (Sum.inl (i, e)) (Sum.inl (j, e')) (by simp [hC, cap, Ne.symm he])]; ring
        · intro h; exact absurd (mem_univ _) h
      show ∑ b, (F b (Sum.inl (i, e)) - F (Sum.inl (i, e)) b) = _
      rw [Fintype.sum_sum_type, p1, p2]; ring
    have promise : ∀ x : ι × E, net F (Sum.inr x)
        = w x + ∑ y ∈ univ.filter (fun y => up par y = some x), X y - X x := by
      intro x
      have p1 : ∑ y : ι × E, (F (Sum.inl y) (Sum.inr x) - F (Sum.inr x) (Sum.inl y)) = w x := by
        rw [Finset.sum_eq_single x]
        · rw [z (Sum.inr x) (Sum.inl x) rfl, sub_zero]
        · intro y _ hy
          rw [z (Sum.inr x) (Sum.inl y) rfl,
            z (Sum.inl y) (Sum.inr x) (by simp [hC, cap, hy])]; ring
        · intro h; exact absurd (mem_univ _) h
      have p2 : ∑ y : ι × E, F (Sum.inr y) (Sum.inr x)
          = ∑ y ∈ univ.filter (fun y => up par y = some x), X y := by
        rw [Finset.sum_filter]
        apply Finset.sum_congr rfl
        intro y _
        split_ifs with h
        · symm
          apply Finset.sum_eq_single x
          · intro y' _ hy'
            apply z
            have : ¬ (x = y') := fun h' => hy' h'.symm
            simp [hC, cap, h, this]
          · intro h; exact absurd (mem_univ _) h
        · exact z _ _ (by simp [hC, cap, h])
      show ∑ b, (F b (Sum.inr x) - F (Sum.inr x) b) = _
      rw [Fintype.sum_sum_type, p1, Finset.sum_sub_distrib, p2]
      simp only [X]; ring
    have b1 : ∀ x : ι × E, w x ≤ β x.2 * (net (f x.2) x.1 + k x) := by
      intro x
      have h1 : -(β x.2 * k x) ≤ net F (Sum.inl x) := hneed (Sum.inl x)
      rw [purse] at h1
      linarith
    obtain ⟨P, hP, hQP⟩ := worth par depth hd (fun x => β x.2 * (g x + net (f x.2) x.1))
      (fun x => β x.2 * d x + X x) (by
        intro x
        have h1 : β x.2 * d x - ∑ y ∈ univ.filter (fun y => up par y = some x), β y.2 * d y
            - β x.2 * (g x - k x) ≤ net F (Sum.inr x) := hneed (Sum.inr x)
        rw [promise] at h1
        have h2 := b1 x
        simp only [Finset.sum_add_distrib]
        linarith)
    refine ⟨f, ?_, P, hP, fun x => ⟨?_, ?_⟩⟩
    · intro e i j
      have h1 := hF (Sum.inl (i, e)) (Sum.inl (j, e))
      have h2 : C (Sum.inl (i, e)) (Sum.inl (j, e)) = β e * c e i j := by simp [hC, cap]
      rw [h2] at h1
      refine ⟨div_nonneg h1.1 (hβ e).le, ?_⟩
      show F (Sum.inl (i, e)) (Sum.inl (j, e)) / β e ≤ c e i j
      rw [div_le_iff₀ (hβ e)]; linarith [h1.2]
    · have h1 := (w0 x).trans (b1 x)
      have := nonneg_of_mul_nonneg_right h1 (hβ x.2)
      linarith
    · have := hQP x
      simp only at this
      linarith [X0 x]
end NWO27
#print axioms NWO27.time_and_chance
