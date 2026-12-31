/- Formal proofs: one fairest division, with limited links and limited trust (Theorem 79.7). -/
import Mathlib
import NWO6
open Finset
open NWO6 (net capIn net_sum bump net_bump continuous_net)

namespace NWO23
variable {ι : Type} [Fintype ι] [DecidableEq ι]

def Box (c f : ι → ι → ℝ) : Prop := ∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j

theorem net_mix (f g : ι → ι → ℝ) (a b : ℝ) (i : ι) :
    net (fun x y => a * f x y + b * g x y) i = a * net f i + b * net g i := by
  unfold net
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _; ring

theorem box_mix {c f g : ι → ι → ℝ} (hf : Box c f) (hg : Box c g) (a b : ℝ) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (hab : a + b = 1) : Box c (fun x y => a * f x y + b * g x y) := by
  intro i j
  have h1 := mul_nonneg ha (hf i j).1
  have h2 := mul_nonneg hb (hg i j).1
  have h3 := mul_le_mul_of_nonneg_left (hf i j).2 ha
  have h4 := mul_le_mul_of_nonneg_left (hg i j).2 hb
  have h5 : a * c i j + b * c i j = c i j := by rw [← add_mul, hab, one_mul]
  show 0 ≤ a * f i j + b * g i j ∧ a * f i j + b * g i j ≤ c i j
  exact ⟨by linarith, by linarith⟩

theorem cut_le {c f : ι → ι → ℝ} (hf : Box c f) (A : Finset ι) :
    ∑ i ∈ A, net f i ≤ capIn c A := by
  rw [net_sum]; unfold capIn
  apply Finset.sum_le_sum; intro i _
  apply Finset.sum_le_sum; intro j _
  linarith [(hf j i).2, (hf i j).1]

theorem cut_eq {c f : ι → ι → ℝ} (A : Finset ι)
    (h : ∀ i ∈ A, ∀ j, j ∉ A → f j i = c j i ∧ f i j = 0) :
    ∑ i ∈ A, net f i = capIn c A := by
  rw [net_sum]; unfold capIn
  apply Finset.sum_congr rfl; intro i hi
  apply Finset.sum_congr rfl; intro j hj
  have := h i hi j (Finset.mem_filter.1 hj).2
  rw [this.1, this.2, sub_zero]

theorem net_total (f : ι → ι → ℝ) : ∑ i, net f i = 0 := by
  rw [net_sum]; simp

/-- the unit list: one more for b, one less for a -/
def e1 (a b i : ι) : ℝ := (if i = b then 1 else 0) - (if i = a then 1 else 0)

/-- Money can be moved from a to b, perhaps through others. -/
def Push (c f : ι → ι → ℝ) (a b : ι) : Prop :=
  ∃ ε : ℝ, 0 < ε ∧ ∃ f', Box c f' ∧ ∀ i, net f' i = net f i + ε * e1 a b i

theorem push_less {c f : ι → ι → ℝ} (hf : Box c f) {a b : ι} {ε η : ℝ} (hη : 0 < η) (hle : η ≤ ε)
    {f' : ι → ι → ℝ} (hb : Box c f') (hn : ∀ i, net f' i = net f i + ε * e1 a b i) :
    ∃ g, Box c g ∧ ∀ i, net g i = net f i + η * e1 a b i := by
  have hε : 0 < ε := lt_of_lt_of_le hη hle
  have h0 : 0 ≤ η / ε := by positivity
  have h1 : η / ε ≤ 1 := (div_le_one hε).2 hle
  refine ⟨_, box_mix hf hb (1 - η / ε) (η / ε) (by linarith) h0 (by ring), ?_⟩
  intro i
  rw [net_mix, hn i]
  have : η / ε * ε = η := div_mul_cancel₀ η hε.ne'
  calc (1 - η / ε) * net f i + η / ε * (net f i + ε * e1 a b i)
      = net f i + (η / ε * ε) * e1 a b i := by ring
    _ = _ := by rw [this]

theorem push_refl {c f : ι → ι → ℝ} (hf : Box c f) (a : ι) : Push c f a a :=
  ⟨1, one_pos, f, hf, fun i => by simp [e1]⟩

theorem push_trans {c f : ι → ι → ℝ} (hf : Box c f) {a b d : ι}
    (h1 : Push c f a b) (h2 : Push c f b d) : Push c f a d := by
  obtain ⟨ε1, p1, f1, b1, n1⟩ := h1
  obtain ⟨ε2, p2, f2, b2, n2⟩ := h2
  have hm : 0 < min ε1 ε2 := lt_min p1 p2
  obtain ⟨g1, B1, N1⟩ := push_less hf hm (min_le_left _ _) b1 n1
  obtain ⟨g2, B2, N2⟩ := push_less hf hm (min_le_right _ _) b2 n2
  refine ⟨min ε1 ε2 / 2, by linarith, _, box_mix B1 B2 (1/2) (1/2) (by norm_num) (by norm_num)
    (by norm_num), ?_⟩
  intro i
  rw [net_mix, N1 i, N2 i]
  unfold e1; ring

theorem push_edge {c f : ι → ι → ℝ} (hf : Box c f) {a b : ι} (h : f a b < c a b) :
    Push c f a b := by
  refine ⟨c a b - f a b, by linarith, bump f a b (c a b - f a b), ?_, ?_⟩
  · intro i j
    by_cases hij : i = a ∧ j = b
    · obtain ⟨rfl, rfl⟩ := hij
      simp only [bump, and_self, if_true]
      constructor <;> linarith [(hf i j).1]
    · simp only [bump, hij, if_false, add_zero]; exact hf i j
  · intro i
    rw [net_bump]; unfold e1; split_ifs <;> ring

theorem push_back {c f : ι → ι → ℝ} (hf : Box c f) {a b : ι} (h : 0 < f b a) :
    Push c f a b := by
  refine ⟨f b a, h, bump f b a (-f b a), ?_, ?_⟩
  · intro i j
    by_cases hij : i = b ∧ j = a
    · obtain ⟨rfl, rfl⟩ := hij
      simp only [bump, and_self, if_true]
      constructor <;> linarith [(hf i j).2]
    · simp only [bump, hij, if_false, add_zero]; exact hf i j
  · intro i
    rw [net_bump]; unfold e1; split_ifs <;> ring

/-- the sum of squares when η moves from a to b -/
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

/-- Payments within the limits in which each gives at most what she can be trusted with. -/
def Feas (c : ι → ι → ℝ) (k : ι → ℝ) (f : ι → ι → ℝ) : Prop := Box c f ∧ ∀ i, -k i ≤ net f i

/-- the poor: those whose gain is at most s -/
noncomputable def low (y : ι → ℝ) (s : ℝ) : Finset ι := univ.filter (fun i => y i ≤ s)

/-- Theorem 79.7(iii): for each level s a group A shows that those below cannot have more. -/
theorem level {c : ι → ι → ℝ} {k g : ι → ℝ} {f : ι → ι → ℝ} (hf : Feas c k f)
    (hmin : ∀ f', Feas c k f' → ∑ i, (g i + net f i) ^ 2 ≤ ∑ i, (g i + net f' i) ^ 2) (s : ℝ) :
    ∃ A, low (fun i => g i + net f i) s ⊆ A ∧
      ∑ i ∈ low (fun i => g i + net f i) s, (g i + net f i)
        = ∑ i ∈ low (fun i => g i + net f i) s, g i
          + ∑ i ∈ A \ low (fun i => g i + net f i) s, k i + capIn c A := by
  classical
  set T := low (fun i => g i + net f i) s with hT
  let D : ι → Prop := fun d => s < g d + net f d ∧ -k d < net f d
  let A : Finset ι := univ.filter (fun i => ∀ d, D d → ¬ Push c f d i)
  have memA : ∀ i, i ∈ A ↔ ∀ d, D d → ¬ Push c f d i := by
    intro i; simp [A]
  have memT : ∀ i, i ∈ T ↔ g i + net f i ≤ s := by intro i; simp [hT, low]
  have hTA : T ⊆ A := by
    intro i hi
    rw [memA]
    rintro d ⟨hd1, hd2⟩ ⟨ε, he, f', hb, hn⟩
    have hi' := (memT i).1 hi
    have hdi : d ≠ i := by rintro rfl; linarith
    set η := min ε (min (net f d + k d) ((g d + net f d - (g i + net f i)) / 2)) with hη
    have h0 : 0 < η := lt_min he (lt_min (by linarith) (by linarith))
    have h1 : η ≤ ε := min_le_left _ _
    have h2 : η ≤ net f d + k d := (min_le_right _ _).trans (min_le_left _ _)
    have h3 : η ≤ (g d + net f d - (g i + net f i)) / 2 := (min_le_right _ _).trans (min_le_right _ _)
    obtain ⟨f2, B2, N2⟩ := push_less hf.1 h0 h1 hb hn
    have F2 : Feas c k f2 := by
      refine ⟨B2, fun j => ?_⟩
      rw [N2 j]
      have := hf.2 j
      by_cases hj : j = d
      · subst hj; simp only [e1, if_neg hdi, if_true]; linarith
      · simp only [e1, if_neg hj, sub_zero]
        split_ifs <;> linarith
    have := hmin f2 F2
    have e : ∀ j, g j + net f2 j = (g j + net f j) + η * e1 d i j := by intro j; rw [N2 j]; ring
    simp only [e] at this
    rw [quad (fun j => g j + net f j) hdi η] at this
    nlinarith
  have hcut : ∑ i ∈ A, net f i = capIn c A := by
    apply cut_eq
    intro i hi j hj
    rw [memA] at hi hj
    push_neg at hj
    obtain ⟨d, hd, hp⟩ := hj
    constructor
    · by_contra hne
      exact hi d hd (push_trans hf.1 hp (push_edge hf.1 (lt_of_le_of_ne (hf.1 j i).2 hne)))
    · by_contra hne
      exact hi d hd (push_trans hf.1 hp (push_back hf.1 (lt_of_le_of_ne (hf.1 i j).1 (Ne.symm hne))))
  have hk : ∀ i ∈ A \ T, net f i = -k i := by
    intro i hi
    rw [Finset.mem_sdiff, memA, memT] at hi
    apply le_antisymm _ (hf.2 i)
    by_contra h
    push_neg at h
    exact hi.1 i ⟨not_le.1 hi.2, h⟩ (push_refl hf.1 i)
  refine ⟨A, hTA, ?_⟩
  have h1 := Finset.sum_sdiff (f := fun i => net f i) hTA
  rw [Finset.sum_congr rfl hk, Finset.sum_neg_distrib, hcut] at h1
  rw [Finset.sum_add_distrib]
  linarith

/-- no other arrangement gives the poor more -/
theorem poor_best {c : ι → ι → ℝ} {k g : ι → ℝ} {f : ι → ι → ℝ} (hf : Feas c k f)
    (hmin : ∀ f', Feas c k f' → ∑ i, (g i + net f i) ^ 2 ≤ ∑ i, (g i + net f' i) ^ 2) (s : ℝ)
    {f' : ι → ι → ℝ} (hf' : Feas c k f') :
    ∑ i ∈ low (fun i => g i + net f i) s, (g i + net f' i)
      ≤ ∑ i ∈ low (fun i => g i + net f i) s, (g i + net f i) := by
  obtain ⟨A, hTA, h⟩ := level hf hmin s
  rw [h, Finset.sum_add_distrib]
  have h1 := Finset.sum_sdiff (f := fun i => net f' i) hTA
  have h2 := cut_le hf'.1 A
  have h3 : ∑ i ∈ A \ low (fun i => g i + net f i) s, -k i
      ≤ ∑ i ∈ A \ low (fun i => g i + net f i) s, net f' i :=
    Finset.sum_le_sum fun i _ => hf'.2 i
  rw [Finset.sum_neg_distrib] at h3
  linarith

/-- the arrangement with the least sum of squares exists -/
theorem least_squares (c : ι → ι → ℝ) (k g : ι → ℝ) (hne : ∃ f, Feas c k f) :
    ∃ f, Feas c k f ∧ ∀ f', Feas c k f' → ∑ i, (g i + net f i) ^ 2 ≤ ∑ i, (g i + net f' i) ^ 2 := by
  let K : Set (ι → ι → ℝ) := Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
  have hK : IsCompact K := isCompact_univ_pi (fun i => isCompact_univ_pi (fun j => isCompact_Icc))
  have hC : IsClosed {f : ι → ι → ℝ | ∀ i, -k i ≤ net f i} := by
    have : {f : ι → ι → ℝ | ∀ i, -k i ≤ net f i} = ⋂ i, {f | -k i ≤ net f i} := by
      ext f; simp
    rw [this]
    exact isClosed_iInter fun i => isClosed_le continuous_const (continuous_net i)
  have hQ : IsCompact (K ∩ {f : ι → ι → ℝ | ∀ i, -k i ≤ net f i}) := hK.inter_right hC
  have key : ∀ f, f ∈ K ∩ {f : ι → ι → ℝ | ∀ i, -k i ≤ net f i} ↔ Feas c k f := by
    intro f
    constructor
    · rintro ⟨h1, h2⟩; exact ⟨fun i j => h1 i trivial j trivial, h2⟩
    · rintro ⟨h1, h2⟩; exact ⟨fun i _ j _ => h1 i j, h2⟩
  obtain ⟨f0, h0⟩ := hne
  have hcont : Continuous (fun f : ι → ι → ℝ => ∑ i, (g i + net f i) ^ 2) := by
    apply continuous_finset_sum; intro i _
    exact (continuous_const.add (continuous_net i)).pow 2
  obtain ⟨f, hfQ, hm⟩ := hQ.exists_isMinOn ⟨f0, (key f0).2 h0⟩ hcont.continuousOn
  exact ⟨f, (key f).1 hfQ, fun f' hf' => hm ((key f').2 hf')⟩

/-- a concave function has a slope at every point -/
theorem slope {φ : ℝ → ℝ} (h : ConcaveOn ℝ Set.univ φ) :
    ∃ p : ℝ → ℝ, ∀ x y, φ y ≤ φ x + p x * (y - x) := by
  have key : ∀ x, ∃ p : ℝ, ∀ y, φ y ≤ φ x + p * (y - x) := by
    intro x
    let S : Set ℝ := {q | ∃ z, x < z ∧ q = (φ z - φ x) / (z - x)}
    have ub : ∀ y, y < x → ∀ q ∈ S, q ≤ (φ x - φ y) / (x - y) := by
      rintro y hy q ⟨z, hz, rfl⟩
      exact h.slope_anti_adjacent (Set.mem_univ _) (Set.mem_univ _) hy hz
    have hb : BddAbove S := ⟨_, ub (x - 1) (by linarith)⟩
    have hn : S.Nonempty := ⟨_, x + 1, by linarith, rfl⟩
    refine ⟨sSup S, fun y => ?_⟩
    rcases lt_trichotomy y x with hy | rfl | hy
    · have h1 : sSup S ≤ (φ x - φ y) / (x - y) := csSup_le hn (ub y hy)
      rw [le_div_iff₀ (by linarith)] at h1
      nlinarith
    · simp
    · have h1 : (φ y - φ x) / (y - x) ≤ sSup S := le_csSup hb ⟨y, hy, rfl⟩
      rw [div_le_iff₀ (by linarith)] at h1
      linarith
  choose p hp using key
  exact ⟨p, hp⟩

theorem slope_falls {φ p : ℝ → ℝ} (hp : ∀ x y, φ y ≤ φ x + p x * (y - x)) {a b : ℝ} (h : a ≤ b) :
    p b ≤ p a := by
  rcases eq_or_lt_of_le h with rfl | h
  · exact le_rfl
  · have h1 := hp a b
    have h2 := hp b a
    have : 0 ≤ (p a - p b) * (b - a) := by linarith
    have := nonneg_of_mul_nonneg_left this (by linarith)
    linarith

/-- adding up by levels -/
theorem levels (y d : ι → ℝ) (p : ℝ → ℝ) (hp : ∀ a b, a ≤ b → p b ≤ p a)
    (hd : ∀ s, ∑ i ∈ low y s, d i ≤ 0) :
    ∀ n : ℕ, ∀ M, (low y M).card = n → ∑ i ∈ low y M, p (y i) * d i ≤ p M * ∑ i ∈ low y M, d i := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro M hn
    rcases (low y M).eq_empty_or_nonempty with h | h
    · rw [h]; simp
    obtain ⟨m, hm, hmax⟩ := Finset.exists_max_image (low y M) y h
    have hmM : y m ≤ M := by simpa [low] using hm
    have hT : low y M = low y (y m) := by
      ext i
      constructor
      · intro hi; simpa [low] using hmax i hi
      · intro hi
        have : y i ≤ y m := by simpa [low] using hi
        simpa [low] using this.trans hmM
    let T' : Finset ι := univ.filter (fun i => y i < y m)
    have part : ∑ i ∈ T', p (y i) * d i ≤ p (y m) * ∑ i ∈ T', d i := by
      rcases T'.eq_empty_or_nonempty with h' | h'
      · rw [h']; simp
      obtain ⟨m', hm', hmax'⟩ := Finset.exists_max_image T' y h'
      have hlt : y m' < y m := by simpa [T'] using hm'
      have hT' : T' = low y (y m') := by
        ext i
        constructor
        · intro hi; simpa [low] using hmax' i hi
        · intro hi
          have : y i ≤ y m' := by simpa [low] using hi
          simpa [T'] using lt_of_le_of_lt this hlt
      have hc : (low y (y m')).card < n := by
        rw [← hn, ← hT']
        apply Finset.card_lt_card
        refine ⟨?_, ?_⟩
        · intro i hi
          have : y i < y m := by simpa [T'] using hi
          simpa [low] using this.le.trans hmM
        · intro hsub
          have := hsub hm
          simp [T'] at this
      have h1 := ih _ hc (y m') rfl
      rw [← hT'] at h1
      have h2 : ∑ i ∈ T', d i ≤ 0 := by rw [hT']; exact hd _
      have h3 := hp _ _ hlt.le
      nlinarith
    have split : ∀ F : ι → ℝ, ∑ i ∈ low y M, F i
        = ∑ i ∈ T', F i + ∑ i ∈ univ.filter (fun i => y i = y m), F i := by
      intro F
      rw [hT, ← Finset.sum_union]
      · apply Finset.sum_congr _ (fun _ _ => rfl)
        ext i; simp [low, T', le_iff_lt_or_eq]
      · rw [Finset.disjoint_left]
        intro i h1 h2
        simp [T'] at h1 h2
        linarith
    have top : ∑ i ∈ univ.filter (fun i => y i = y m), p (y i) * d i
        = p (y m) * ∑ i ∈ univ.filter (fun i => y i = y m), d i := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro i hi
      rw [(Finset.mem_filter.1 hi).2]
    have h4 := hd M
    have h5 := hp _ _ hmM
    have h6 := split d
    rw [split (fun i => p (y i) * d i), top]
    have h7 : p (y m) * ∑ i ∈ low y M, d i ≤ p M * ∑ i ∈ low y M, d i :=
      mul_le_mul_of_nonpos_right h5 h4
    rw [h6] at h7 ⊢
    linarith

/-- every judge with a concave measure agrees -/
theorem judges {c : ι → ι → ℝ} {k g : ι → ℝ} {f : ι → ι → ℝ} (hf : Feas c k f)
    (hmin : ∀ f', Feas c k f' → ∑ i, (g i + net f i) ^ 2 ≤ ∑ i, (g i + net f' i) ^ 2)
    {φ : ℝ → ℝ} (hφ : ConcaveOn ℝ Set.univ φ) {f' : ι → ι → ℝ} (hf' : Feas c k f') :
    ∑ i, φ (g i + net f' i) ≤ ∑ i, φ (g i + net f i) := by
  obtain ⟨p, hp⟩ := slope hφ
  set y : ι → ℝ := fun i => g i + net f i with hy
  set d : ι → ℝ := fun i => net f' i - net f i with hd
  have hlev : ∀ s, ∑ i ∈ low y s, d i ≤ 0 := by
    intro s
    have := poor_best hf hmin s hf'
    simp only [hd, Finset.sum_sub_distrib]
    simp only [Finset.sum_add_distrib] at this
    linarith
  have all : low y (∑ i, |y i|) = univ := by
    ext i
    simp only [low, mem_filter, mem_univ, true_and, iff_true]
    exact (le_abs_self _).trans
      (Finset.single_le_sum (f := fun i => |y i|) (fun i _ => abs_nonneg _) (mem_univ i))
  have h1 := levels y d p (fun a b h => slope_falls hp h) hlev _ (∑ i, |y i|) rfl
  rw [all] at h1
  have h2 : ∑ i, d i = 0 := by
    simp only [hd, Finset.sum_sub_distrib, net_total, sub_self]
  rw [h2, mul_zero] at h1
  have h3 : ∑ i, φ (g i + net f' i) ≤ ∑ i, (φ (y i) + p (y i) * d i) := by
    apply Finset.sum_le_sum
    intro i _
    have := hp (y i) (g i + net f' i)
    have e : g i + net f' i - y i = d i := by simp only [hy, hd]; ring
    rwa [e] at this
  rw [Finset.sum_add_distrib] at h3
  linarith

/-- the m smallest gains -/
theorem smallest {c : ι → ι → ℝ} {k g : ι → ℝ} {f : ι → ι → ℝ} (hf : Feas c k f)
    (hmin : ∀ f', Feas c k f' → ∑ i, (g i + net f i) ^ 2 ≤ ∑ i, (g i + net f' i) ^ 2)
    {f' : ι → ι → ℝ} (hf' : Feas c k f') (B : Finset ι) :
    ∃ B' : Finset ι, B'.card = B.card ∧
      ∑ i ∈ B', (g i + net f' i) ≤ ∑ i ∈ B, (g i + net f i) := by
  set z : ι → ℝ := fun i => g i + net f' i with hz
  obtain ⟨B', hB', hbest⟩ := Finset.exists_min_image (Finset.powersetCard B.card (univ : Finset ι))
    (fun C => ∑ i ∈ C, z i) ⟨B, Finset.mem_powersetCard.2 ⟨Finset.subset_univ _, rfl⟩⟩
  have hc : B'.card = B.card := (Finset.mem_powersetCard.1 hB').2
  refine ⟨B', hc, ?_⟩
  rcases B'.eq_empty_or_nonempty with h | h
  · have : B = ∅ := by rw [← Finset.card_eq_zero, ← hc, h]; rfl
    rw [h, this]; simp
  obtain ⟨m, hm, hmax⟩ := Finset.exists_max_image B' z h
  have out : ∀ j, j ∉ B' → z m ≤ z j := by
    intro j hj
    have hj' : j ∉ B'.erase m := fun h => hj (Finset.mem_of_mem_erase h)
    have h1 : (insert j (B'.erase m)).card = B.card := by
      rw [Finset.card_insert_of_not_mem hj', Finset.card_erase_add_one hm, hc]
    have h2 := hbest _ (Finset.mem_powersetCard.2 ⟨Finset.subset_univ _, h1⟩)
    simp only at h2
    rw [Finset.sum_insert hj', ← Finset.add_sum_erase B' z hm] at h2
    linarith
  have hcon : ConcaveOn ℝ Set.univ (fun x : ℝ => min x (z m)) :=
    (concaveOn_id convex_univ).inf (concaveOn_const (z m) convex_univ)
  have key := judges hf hmin hcon hf'
  have s1 := Finset.sum_sdiff (f := fun i => min (z i) (z m)) (Finset.subset_univ B')
  have s2 := Finset.sum_sdiff (f := fun i => min (g i + net f i) (z m)) (Finset.subset_univ B)
  have a1 : ∑ i ∈ univ \ B', min (z i) (z m) = ((univ \ B').card : ℝ) * z m := by
    rw [Finset.sum_congr rfl (fun i hi => min_eq_right (out i (Finset.mem_sdiff.1 hi).2))]
    simp
  have a2 : ∑ i ∈ B', min (z i) (z m) = ∑ i ∈ B', z i :=
    Finset.sum_congr rfl (fun i hi => min_eq_left (hmax i hi))
  have a3 : ∑ i ∈ univ \ B, min (g i + net f i) (z m) ≤ ((univ \ B).card : ℝ) * z m := by
    calc _ ≤ ∑ _i ∈ univ \ B, z m := Finset.sum_le_sum (fun i _ => min_le_right _ _)
      _ = _ := by simp
  have a4 : ∑ i ∈ B, min (g i + net f i) (z m) ≤ ∑ i ∈ B, (g i + net f i) :=
    Finset.sum_le_sum (fun i _ => min_le_left _ _)
  have a5 : (univ \ B').card = (univ \ B).card := by
    rw [Finset.card_sdiff (Finset.subset_univ _), Finset.card_sdiff (Finset.subset_univ _), hc]
  rw [a5] at a1
  have a6 : ∑ i, min (g i + net f' i) (z m) = ∑ i, min (z i) (z m) := rfl
  linarith

/-- Theorem 79.7, parts (i) to (iii), in full. -/
theorem one_fairest_division (c : ι → ι → ℝ) (k g : ι → ℝ) (hne : ∃ f, Feas c k f) :
    ∃ f, Feas c k f ∧
      (∀ φ : ℝ → ℝ, ConcaveOn ℝ Set.univ φ → ∀ f', Feas c k f' →
        ∑ i, φ (g i + net f' i) ≤ ∑ i, φ (g i + net f i)) ∧
      (∀ φ : ℝ → ℝ, StrictConcaveOn ℝ Set.univ φ → ∀ f', Feas c k f' →
        ∑ i, φ (g i + net f' i) = ∑ i, φ (g i + net f i) →
        ∀ i, g i + net f' i = g i + net f i) ∧
      (∀ f', Feas c k f' → ∀ B : Finset ι, ∃ B' : Finset ι, B'.card = B.card ∧
        ∑ i ∈ B', (g i + net f' i) ≤ ∑ i ∈ B, (g i + net f i)) ∧
      (∀ l f', Feas c k f' → (∀ i, l ≤ g i + net f' i) → ∀ i, l ≤ g i + net f i) ∧
      ∀ s, ∃ A, low (fun i => g i + net f i) s ⊆ A ∧
        ∑ i ∈ low (fun i => g i + net f i) s, (g i + net f i)
          = ∑ i ∈ low (fun i => g i + net f i) s, g i
            + ∑ i ∈ A \ low (fun i => g i + net f i) s, k i + capIn c A := by
  obtain ⟨f, hf, hmin⟩ := least_squares c k g hne
  refine ⟨f, hf, fun φ hφ f' hf' => judges hf hmin hφ hf', ?_,
    fun f' hf' B => smallest hf hmin hf' B, ?_, level hf hmin⟩
  · intro φ hφ f' hf' heq
    by_contra hcon
    push_neg at hcon
    obtain ⟨i0, h0⟩ := hcon
    let m : ι → ι → ℝ := fun x y => (1/2) * f' x y + (1/2) * f x y
    have hm : Feas c k m := by
      refine ⟨box_mix hf'.1 hf.1 _ _ (by norm_num) (by norm_num) (by norm_num), fun i => ?_⟩
      show -k i ≤ net (fun x y => (1/2) * f' x y + (1/2) * f x y) i
      rw [net_mix]; linarith [hf'.2 i, hf.2 i]
    have h1 := judges hf hmin hφ.concaveOn hm
    have e : ∀ i, g i + net m i = (1/2) * (g i + net f' i) + (1/2) * (g i + net f i) := by
      intro i
      show g i + net (fun x y => (1/2) * f' x y + (1/2) * f x y) i = _
      rw [net_mix]; ring
    have h2 : ∑ i, ((1/2) * φ (g i + net f' i) + (1/2) * φ (g i + net f i))
        < ∑ i, φ (g i + net m i) := by
      apply Finset.sum_lt_sum
      · intro i _
        rw [e i]
        have := hφ.concaveOn.2 (Set.mem_univ (g i + net f' i)) (Set.mem_univ (g i + net f i))
          (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
        simpa only [smul_eq_mul] using this
      · refine ⟨i0, mem_univ _, ?_⟩
        rw [e i0]
        have := hφ.2 (Set.mem_univ (g i0 + net f' i0)) (Set.mem_univ (g i0 + net f i0)) h0
          (by norm_num : (0:ℝ) < 1/2) (by norm_num : (0:ℝ) < 1/2) (by norm_num)
        simpa only [smul_eq_mul] using this
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, heq] at h2
    linarith
  · intro l f' hf' hl i
    obtain ⟨m, _, hm⟩ := Finset.exists_min_image univ (fun i => g i + net f i) ⟨i, mem_univ i⟩
    have h1 := poor_best hf hmin (g m + net f m) hf'
    set T := low (fun i => g i + net f i) (g m + net f m) with hT
    have hmT : m ∈ T := by simp [hT, low]
    have h2 : (T.card : ℝ) * l ≤ ∑ i ∈ T, (g i + net f' i) := by
      calc (T.card : ℝ) * l = ∑ _i ∈ T, l := by simp
        _ ≤ _ := Finset.sum_le_sum (fun i _ => hl i)
    have h3 : ∑ i ∈ T, (g i + net f i) ≤ (T.card : ℝ) * (g m + net f m) := by
      calc _ ≤ ∑ _i ∈ T, (g m + net f m) := Finset.sum_le_sum (fun i hi => by
              have := hi; simp only [hT, low, mem_filter] at this; exact this.2)
        _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]
    have hpos : (0:ℝ) < T.card := by exact_mod_cast Finset.card_pos.2 ⟨m, hmT⟩
    have h4 : l ≤ g m + net f m := le_of_mul_le_mul_left (h2.trans (h1.trans h3)) hpos
    exact h4.trans (hm i (mem_univ i))
end NWO23
#print axioms NWO23.one_fairest_division
