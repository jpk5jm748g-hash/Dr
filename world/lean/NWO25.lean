/- Formal proofs: what can be had by all, with several plans and with payments that change
   (Theorem 79.5), after the formula of NWO3. -/
import Mathlib
import NWO3
open Finset
open NWO (net capIn trust)

namespace NWO25
variable {n : ℕ}

def Box (c f : Fin n → Fin n → ℝ) : Prop := ∀ i j, 0 ≤ f i j ∧ f i j ≤ c i j

/-- The same payments in every period give everybody l, everybody can pay, nobody is tempted. -/
def Holds (c : Fin n → Fin n → ℝ) (g h ρ : Fin n → ℝ) (δ l : ℝ) : Prop :=
  ∃ f, Box c f ∧ ∀ i, l ≤ g i + net f i ∧ 0 ≤ h i + net f i ∧
    ρ i ≤ h i + net f i + δ / (1 - δ) * (g i + net f i)

/-- Payments x s in period s, whatever they depend on: everybody can pay, nobody is tempted in
any period, and on average over time everybody has at least l. -/
def Course (c : Fin n → Fin n → ℝ) (g h ρ : Fin n → ℝ) (δ l : ℝ) : Prop :=
  ∃ x : ℕ → Fin n → Fin n → ℝ, (∀ s, Box c (x s)) ∧ (∀ s i, 0 ≤ h i + net (x s) i) ∧
    (∀ s i, ρ i ≤ h i + net (x s) i + δ * ∑' r : ℕ, δ ^ r * (g i + net (x (s + 1 + r)) i)) ∧
    ∀ ε : ℝ, 0 < ε → ∃ N0 : ℕ, ∀ N : ℕ, N0 ≤ N → ∀ i,
      l - ε ≤ g i + (∑ s ∈ range (N + 1), net (x s) i) / ((N : ℝ) + 1)

theorem net_bound {c f : Fin n → Fin n → ℝ} (hf : Box c f) (i : Fin n) :
    |net f i| ≤ ∑ j, (c j i + c i j) := by
  unfold net
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
  rw [abs_le]
  constructor <;> linarith [(hf j i).1, (hf j i).2, (hf i j).1, (hf i j).2]

theorem net_mean (x : ℕ → Fin n → Fin n → ℝ) (M : ℕ) (q : ℝ) (i : Fin n) :
    net (fun a b => (∑ s ∈ range M, x s a b) / q) i = (∑ s ∈ range M, net (x s) i) / q := by
  unfold net
  rw [Finset.sum_comm, Finset.sum_div]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.sum_sub_distrib]; ring

/-- The averages of a course converge to steady payments that hold (Theorem 79.5(ii)). -/
theorem steady (c : Fin n → Fin n → ℝ) (g h ρ : Fin n → ℝ) (δ : ℝ) (h0 : 0 ≤ δ) (h1 : δ < 1)
    (l : ℝ) (H : Course c g h ρ δ l) : Holds c g h ρ δ l := by
  obtain ⟨x, hx, hcash, htrust, havg⟩ := H
  let K : Set (Fin n → Fin n → ℝ) :=
    Set.pi Set.univ (fun i => Set.pi Set.univ (fun j => Set.Icc 0 (c i j)))
  have hK : IsCompact K := isCompact_univ_pi (fun i => isCompact_univ_pi (fun j => isCompact_Icc))
  let F : ℕ → Fin n → Fin n → ℝ := fun N a b => (∑ s ∈ range (N + 1), x s a b) / ((N : ℝ) + 1)
  have pos : ∀ N : ℕ, (0:ℝ) < (N : ℝ) + 1 := fun N => by positivity
  have hF : ∀ N, F N ∈ K := by
    intro N a _ b _
    constructor
    · exact div_nonneg (Finset.sum_nonneg fun s _ => (hx s a b).1) (pos N).le
    · show (∑ s ∈ range (N + 1), x s a b) / ((N : ℝ) + 1) ≤ c a b
      rw [div_le_iff₀ (pos N)]
      calc _ ≤ ∑ _s ∈ range (N + 1), c a b := Finset.sum_le_sum fun s _ => (hx s a b).2
        _ = _ := by simp; ring
  obtain ⟨f, hfK, φ, hφ, hlim⟩ := hK.tendsto_subseq hF
  have netF : ∀ N i, net (F N) i = (∑ s ∈ range (N + 1), net (x s) i) / ((N : ℝ) + 1) :=
    fun N i => net_mean x (N + 1) _ i
  have lim : ∀ i, Filter.Tendsto (fun k => net (F (φ k)) i) Filter.atTop (nhds (net f i)) :=
    fun i => ((NWO.continuous_net i).tendsto f).comp hlim
  have small : Filter.Tendsto (fun k => (1:ℝ) / ((φ k : ℝ) + 1)) Filter.atTop (nhds 0) :=
    (tendsto_one_div_add_atTop_nhds_zero_nat).comp hφ.tendsto_atTop
  have hp : 0 < 1 - δ := by linarith
  refine ⟨f, fun i j => hfK i trivial j trivial, fun i => ⟨?_, ?_, ?_⟩⟩
  · -- the common gain
    apply le_of_forall_pos_sub_le
    intro ε hε
    obtain ⟨N0, hN⟩ := havg ε hε
    apply ge_of_tendsto (tendsto_const_nhds.add (lim i))
    filter_upwards [hφ.tendsto_atTop.eventually_ge_atTop N0] with k hk
    rw [netF]; exact hN _ hk i
  · apply ge_of_tendsto (tendsto_const_nhds.add (lim i))
    filter_upwards with k
    rw [netF]
    have : -(h i) ≤ (∑ s ∈ range (φ k + 1), net (x s) i) / ((φ k : ℝ) + 1) := by
      rw [le_div_iff₀ (pos _)]
      calc -(h i) * ((φ k : ℝ) + 1) = ∑ _s ∈ range (φ k + 1), -(h i) := by simp; ring
        _ ≤ _ := Finset.sum_le_sum fun s _ => by linarith [hcash s i]
    linarith
  · -- the future
    set B : ℝ := |g i| + ∑ j, (c j i + c i j) with hB
    let V : ℕ → ℝ := fun s => ∑' r : ℕ, δ ^ r * (g i + net (x (s + r)) i)
    have bd : ∀ s r, ‖δ ^ r * (g i + net (x (s + r)) i)‖ ≤ δ ^ r * B := by
      intro s r
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (pow_nonneg h0 r)]
      apply mul_le_mul_of_nonneg_left _ (pow_nonneg h0 r)
      exact (abs_add _ _).trans (by linarith [net_bound (hx (s + r)) i])
    have geo : HasSum (fun r : ℕ => δ ^ r * B) ((1 - δ)⁻¹ * B) :=
      (hasSum_geometric_of_lt_one h0 h1).mul_right B
    have sumV : ∀ s, Summable fun r : ℕ => δ ^ r * (g i + net (x (s + r)) i) := fun s =>
      Summable.of_norm_bounded _ geo.summable (bd s)
    have bV : ∀ s, |V s| ≤ (1 - δ)⁻¹ * B := fun s => by
      rw [← Real.norm_eq_abs]; exact tsum_of_norm_bounded geo (bd s)
    have rec : ∀ s, V s = g i + net (x s) i + δ * V (s + 1) := by
      intro s
      show ∑' r : ℕ, δ ^ r * (g i + net (x (s + r)) i) = _
      rw [tsum_eq_zero_add (sumV s)]
      simp only [pow_zero, one_mul, add_zero]
      congr 1
      show _ = δ * ∑' r : ℕ, δ ^ r * (g i + net (x (s + 1 + r)) i)
      rw [← tsum_mul_left]
      apply tsum_congr
      intro r
      rw [show s + (r + 1) = s + 1 + r by ring]; ring
    set W : ℝ := (1 - δ)⁻¹ * B with hW
    have each : ∀ N : ℕ, ρ i ≤ h i + net (F N) i + δ / (1 - δ) * (g i + net (F N) i)
        + δ / (1 - δ) * (2 * W) * (1 / ((N : ℝ) + 1)) := by
      intro N
      set M : ℝ := (N : ℝ) + 1 with hM
      set X : ℝ := ∑ s ∈ range (N + 1), net (x s) i with hX
      set Y : ℝ := ∑ s ∈ range (N + 1), V (s + 1) with hY
      have a1 : M * ρ i ≤ M * h i + X + δ * Y := by
        have : ∑ _s ∈ range (N + 1), ρ i
            ≤ ∑ s ∈ range (N + 1), (h i + net (x s) i + δ * V (s + 1)) :=
          Finset.sum_le_sum fun s _ => htrust s i
        rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum] at this
        simp only [Finset.sum_const, card_range, nsmul_eq_mul] at this
        push_cast at this
        rw [hM, hX, hY]; linarith
      have a2 : ∑ s ∈ range (N + 1), V s = M * g i + X + δ * Y := by
        rw [Finset.sum_congr rfl (fun s _ => rec s), Finset.sum_add_distrib,
          Finset.sum_add_distrib, ← Finset.mul_sum]
        simp only [Finset.sum_const, card_range, nsmul_eq_mul]
        push_cast; ring
      have a3 : Y = ∑ s ∈ range (N + 1), V s + V (N + 1) - V 0 := by
        have := Finset.sum_range_sub V (N + 1)
        rw [Finset.sum_sub_distrib] at this
        linarith
      have a4 : (1 - δ) * Y ≤ M * g i + X + 2 * W := by
        have b1 := (abs_le.1 (bV (N + 1))).2
        have b2 := (abs_le.1 (bV 0)).1
        nlinarith
      have hd : 0 ≤ δ / (1 - δ) := div_nonneg h0 hp.le
      have a5 : δ * Y ≤ δ / (1 - δ) * (M * g i + X + 2 * W) := by
        have := mul_le_mul_of_nonneg_left a4 hd
        have e : δ / (1 - δ) * ((1 - δ) * Y) = δ * Y := by
          rw [← mul_assoc, div_mul_cancel₀ δ hp.ne']
        linarith
      have hMp : 0 < M := pos N
      rw [netF]
      have a6 : M * ρ i ≤ M * (h i + X / M + δ / (1 - δ) * (g i + X / M)
          + δ / (1 - δ) * (2 * W) * (1 / M)) := by
        have e1 : M * (X / M) = X := by field_simp
        have e2 : M * (1 / M) = 1 := by field_simp
        have e : M * (h i + X / M + δ / (1 - δ) * (g i + X / M) + δ / (1 - δ) * (2 * W) * (1 / M))
            = M * h i + M * (X / M) + δ / (1 - δ) * (M * g i + M * (X / M))
              + δ / (1 - δ) * (2 * W) * (M * (1 / M)) := by ring
        rw [e, e1, e2]
        calc M * ρ i ≤ M * h i + X + δ * Y := a1
          _ ≤ M * h i + X + δ / (1 - δ) * (M * g i + X + 2 * W) := by linarith
          _ = _ := by ring
      exact le_of_mul_le_mul_left a6 hMp
    have L : Filter.Tendsto (fun k => h i + net (F (φ k)) i + δ / (1 - δ) * (g i + net (F (φ k)) i)
        + δ / (1 - δ) * (2 * W) * (1 / ((φ k : ℝ) + 1))) Filter.atTop
        (nhds (h i + net f i + δ / (1 - δ) * (g i + net f i) + δ / (1 - δ) * (2 * W) * 0)) :=
      ((tendsto_const_nhds.add (lim i)).add
        ((tendsto_const_nhds.add (lim i)).const_mul _)).add (small.const_mul _)
    have := ge_of_tendsto' L (fun k => each (φ k))
    simpa using this

/-- steady payments are a course -/
theorem course_of_steady (c : Fin n → Fin n → ℝ) (g h ρ : Fin n → ℝ) (δ : ℝ) (h0 : 0 ≤ δ)
    (h1 : δ < 1) (l : ℝ) (H : Holds c g h ρ δ l) : Course c g h ρ δ l := by
  obtain ⟨f, hf, H⟩ := H
  refine ⟨fun _ => f, fun _ => hf, fun _ i => (H i).2.1, fun _ i => ?_, fun ε hε => ⟨0, fun N _ i => ?_⟩⟩
  · rw [tsum_mul_right, tsum_geometric_of_lt_one h0 h1]
    have := (H i).2.2
    rw [div_eq_mul_inv, mul_assoc] at this
    exact this
  · have : (∑ _s ∈ range (N + 1), net f i) / ((N : ℝ) + 1) = net f i := by
      have : ((N : ℝ) + 1) ≠ 0 := by positivity
      simp only [Finset.sum_const, card_range, nsmul_eq_mul]
      push_cast; field_simp
    show l - ε ≤ g i + (∑ _s ∈ range (N + 1), net f i) / ((N : ℝ) + 1)
    rw [this]; linarith [(H i).1]

/-- Theorem 79.5 in full. The plans are a in Fin m, δ is the weight of the future, and a plan is
possible if k(A) + c(A) is not negative for any group. There is a greatest common gain Λ over all
plans. Steady payments reach it, no payments that change with time secure more on average, it is
given by the formula (79.5), and two groups of the best plan bound it also after a change. -/
theorem what_all_can_have (hn : 0 < n) {m : ℕ} (c : Fin m → Fin n → Fin n → ℝ)
    (hc : ∀ a i j, 0 ≤ c a i j) (g h ρ : Fin m → Fin n → ℝ) (δ : ℝ) (h0 : 0 ≤ δ) (h1 : δ < 1)
    (possible : ∃ a, ∀ A : Finset (Fin n),
      0 ≤ ∑ i ∈ A, trust (g a i) (h a i) (ρ a i) δ + capIn (c a) A) :
    ∃ Λ : ℝ,
      IsGreatest {l | ∃ a, Holds (c a) (g a) (h a) (ρ a) δ l} Λ ∧
      IsGreatest {l | ∃ a, Course (c a) (g a) (h a) (ρ a) δ l} Λ ∧
      ∃ a, ∃ A T : Finset (Fin n), T ⊆ A ∧ T.Nonempty ∧
        Λ = (∑ i ∈ T, g a i + ∑ i ∈ A \ T, trust (g a i) (h a i) (ρ a i) δ + capIn (c a) A)
              / T.card ∧
        (∀ A' T' : Finset (Fin n), T' ⊆ A' → T'.Nonempty →
          Λ ≤ (∑ i ∈ T', g a i + ∑ i ∈ A' \ T', trust (g a i) (h a i) (ρ a i) δ + capIn (c a) A')
              / T'.card) ∧
        ∀ (c' : Fin n → Fin n → ℝ) (g' h' ρ' : Fin n → ℝ) (l : ℝ), (∀ i j, 0 ≤ c' i j) →
          Holds c' g' h' ρ' δ l →
          l ≤ Λ + ((∑ i ∈ T, g' i - ∑ i ∈ T, g a i)
            + (∑ i ∈ A \ T, trust (g' i) (h' i) (ρ' i) δ
                - ∑ i ∈ A \ T, trust (g a i) (h a i) (ρ a i) δ)
            + (capIn c' A - capIn (c a) A)) / T.card := by
  classical
  let k : Fin m → Fin n → ℝ := fun a i => trust (g a i) (h a i) (ρ a i) δ
  have eq : ∀ a l, Holds (c a) (g a) (h a) (ρ a) δ l ↔ NWO.Settles (c a) (g a) (k a) l := by
    intro a l
    rw [NWO.common_gain_iff (c a) (hc a)]
    exact NWO.what_can_be_had (c a) (hc a) (g a) (h a) (ρ a) δ h1 l
  let P : Finset (Fin m) := univ.filter (fun a => ∀ A : Finset (Fin n),
      0 ≤ ∑ i ∈ A, k a i + capIn (c a) A)
  have hP : P.Nonempty := by
    obtain ⟨a, ha⟩ := possible
    exact ⟨a, by simp only [P, mem_filter, mem_univ, true_and]; exact ha⟩
  have each : ∀ a, ∃ L : ℝ, a ∈ P → IsGreatest {l | NWO.Settles (c a) (g a) (k a) l} L ∧
      (∃ A T : Finset (Fin n), T ⊆ A ∧ T.Nonempty ∧
        L = (∑ i ∈ T, g a i + ∑ i ∈ A \ T, k a i + capIn (c a) A) / T.card) ∧
      ∀ A T : Finset (Fin n), T ⊆ A → T.Nonempty →
        L ≤ (∑ i ∈ T, g a i + ∑ i ∈ A \ T, k a i + capIn (c a) A) / T.card := by
    intro a
    by_cases ha : a ∈ P
    · obtain ⟨L, hL⟩ := NWO.largest_common_gain hn (c a) (hc a) (g a) (k a)
        (by simpa only [P, mem_filter, mem_univ, true_and] using ha)
      exact ⟨L, fun _ => hL⟩
    · exact ⟨0, fun h => absurd h ha⟩
  choose L hL using each
  obtain ⟨a, ha, hbest⟩ := Finset.exists_max_image P L hP
  have inP : ∀ b l, Holds (c b) (g b) (h b) (ρ b) δ l → b ∈ P := by
    intro b l hb
    simp only [P, mem_filter, mem_univ, true_and]
    intro A
    have := (NWO.common_gain_iff (c b) (hc b) (g b) (k b) l).1 ((eq b l).1 hb) A ∅
      (Finset.empty_subset _)
    simpa using this
  have G1 : IsGreatest {l | ∃ a, Holds (c a) (g a) (h a) (ρ a) δ l} (L a) := by
    refine ⟨⟨a, (eq a _).2 (hL a ha).1.1⟩, ?_⟩
    rintro l ⟨b, hb⟩
    have hbP := inP b l hb
    exact ((hL b hbP).1.2 ((eq b l).1 hb)).trans (hbest b hbP)
  obtain ⟨A, T, hTA, hT, hform⟩ := (hL a ha).2.1
  refine ⟨L a, G1, ⟨?_, ?_⟩, a, A, T, hTA, hT, hform, (hL a ha).2.2, ?_⟩
  · obtain ⟨b, hb⟩ := G1.1
    exact ⟨b, course_of_steady _ _ _ _ δ h0 h1 _ hb⟩
  · rintro l ⟨b, hb⟩
    exact G1.2 ⟨b, steady _ _ _ _ δ h0 h1 l hb⟩
  · intro c' g' h' ρ' l hc' hl
    have a1 := (NWO.what_can_be_had c' hc' g' h' ρ' δ h1 l).1 hl A T hTA
    have hpos : (0:ℝ) < T.card := by exact_mod_cast hT.card_pos
    rw [hform, ← add_div, le_div_iff₀ hpos]
    simp only [k]
    linarith
end NWO25
#print axioms NWO25.steady
#print axioms NWO25.what_all_can_have
