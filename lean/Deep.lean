import Mathlib
open Finset Filter Topology
namespace ArchCivil

/-- Theorem H.50 (i): indices ±1 with sum one: the number of flows is odd, q of them have the index -1. -/
theorem H_50_count {ι : Type*} (s : Finset ι) (ind : ι → ℤ) (h : ∀ v ∈ s, ind v = 1 ∨ ind v = -1)
    (hsum : ∑ v ∈ s, ind v = 1) :
    s.card = 2 * (s.filter (fun v => ind v = -1)).card + 1 := by
  classical
  have h1 : ∀ v ∈ s, ind v = 1 - 2 * (if ind v = -1 then 1 else 0) := by
    intro v hv
    rcases h v hv with e | e <;> simp [e]
  rw [sum_congr rfl h1, sum_sub_distrib, ← mul_sum, sum_boole] at hsum
  simp at hsum
  have : (s.card : ℤ) = 2 * ((s.filter (fun v => ind v = -1)).card : ℤ) + 1 := by linarith
  exact_mod_cast this

/-- Theorem H.50 (ii): if every steady flow has the index one, there is exactly one. -/
theorem H_50_unique {ι : Type*} (s : Finset ι) (ind : ι → ℤ) (h : ∀ v ∈ s, ind v = 1)
    (hsum : ∑ v ∈ s, ind v = 1) : s.card = 1 := by
  rw [sum_congr rfl h] at hsum
  simpa using hsum

/-- Theorem H.50 (iii): two flows with the index one force a third with the index -1. -/
theorem H_50_third {ι : Type*} (s : Finset ι) (ind : ι → ℤ) (h : ∀ v ∈ s, ind v = 1 ∨ ind v = -1)
    (hsum : ∑ v ∈ s, ind v = 1) (u v : ι) (hu : u ∈ s) (hv : v ∈ s) (huv : u ≠ v) :
    ∃ w ∈ s, ind w = -1 := by
  by_contra hcon
  push_neg at hcon
  have h1 : ∀ w ∈ s, ind w = 1 := fun w hw => (h w hw).resolve_right (hcon w hw)
  have hc := H_50_unique s ind h1 hsum
  exact huv (card_le_one.1 hc.le u hu v hv)

/-- Theorem Q.27: vanishing loss leaves one solution or a connected set of them. -/
theorem Q_27 {X Y : Type*} [PseudoMetricSpace X] [MetricSpace Y]
    (hball : ∀ (x : X) (r : ℝ), 0 < r → IsConnected (Metric.ball x r))
    (S : ℝ → X → Y) (S0 : X → Set Y)
    (hcont : ContinuousOn (fun p : ℝ × X => S p.1 p.2) (Set.Ioo 0 1 ×ˢ Set.univ))
    (ha0 : ∀ (x : X) (xn : ℕ → X) (yn : ℕ → Y), Tendsto xn atTop (𝓝 x) → (∀ n, yn n ∈ S0 (xn n)) →
      ∃ y ∈ S0 x, ∃ φ : ℕ → ℕ, StrictMono φ ∧ Tendsto (yn ∘ φ) atTop (𝓝 y))
    (ha : ∀ (x : X) (xn : ℕ → X) (νn : ℕ → ℝ), Tendsto xn atTop (𝓝 x) → (∀ n, νn n ∈ Set.Ioo (0:ℝ) 1) →
      Tendsto νn atTop (𝓝 0) →
      ∃ y ∈ S0 x, ∃ φ : ℕ → ℕ, StrictMono φ ∧ Tendsto (fun n => S (νn (φ n)) (xn (φ n))) atTop (𝓝 y))
    (hb : ∀ x, ∀ y ∈ S0 x, ∃ (xn : ℕ → X) (yn : ℕ → Y), Tendsto xn atTop (𝓝 x) ∧
      Tendsto yn atTop (𝓝 y) ∧ ∀ n, S0 (xn n) = {yn n})
    (x : X) : IsCompact (S0 x) ∧ IsPreconnected (S0 x) := by
  -- compactness
  have hcomp : ∀ x, IsCompact (S0 x) := by
    intro x
    apply IsSeqCompact.isCompact
    intro yn hyn
    exact ha0 x (fun _ => x) yn tendsto_const_nhds hyn
  -- neighbourhoods
  have hnbhd : ∀ (x : X) (N : Set Y), IsOpen N → S0 x ⊆ N →
      ∃ δ ∈ Set.Ioo (0:ℝ) 1, ∀ ν ∈ Set.Ioo 0 δ, ∀ x' ∈ Metric.ball x δ, S ν x' ∈ N := by
    intro x N hN hsub
    by_contra hcon
    push_neg at hcon
    have hd : ∀ n : ℕ, (1:ℝ) / (n + 2) ∈ Set.Ioo (0:ℝ) 1 := by
      intro n
      refine ⟨by positivity, ?_⟩
      rw [div_lt_one (by positivity)]
      have : (0:ℝ) ≤ n := Nat.cast_nonneg n
      linarith
    choose ν hν x' hx' hnot using fun n : ℕ => hcon _ (hd n)
    have hlim : Tendsto (fun n : ℕ => (1:ℝ) / (n + 2)) atTop (𝓝 0) := by
      have h := (tendsto_add_atTop_iff_nat 1).2 (tendsto_one_div_add_atTop_nhds_zero_nat : Tendsto (fun n : ℕ => 1 / ((n : ℝ) + 1)) atTop (𝓝 0))
      refine h.congr fun n => ?_
      push_cast; ring_nf
    have hxlim : Tendsto x' atTop (𝓝 x) := by
      rw [tendsto_iff_dist_tendsto_zero]
      exact squeeze_zero (fun _ => dist_nonneg) (fun n => (Metric.mem_ball.1 (hx' n)).le) hlim
    have hνlim : Tendsto ν atTop (𝓝 0) :=
      squeeze_zero (fun n => (hν n).1.le) (fun n => (hν n).2.le) hlim
    obtain ⟨y, hy, φ, -, hφ⟩ := ha x x' ν hxlim (fun n => ⟨(hν n).1, (hν n).2.trans (hd n).2⟩) hνlim
    obtain ⟨n, hn⟩ := (hφ.eventually (hN.mem_nhds (hsub hy))).exists
    exact hnot _ hn
  refine ⟨hcomp x, ?_⟩
  rw [isPreconnected_iff_subset_of_disjoint_closed]
  intro A B hA hB hcover hdisj
  by_contra hcon
  push_neg at hcon
  obtain ⟨hnA, hnB⟩ := hcon
  rw [Set.not_subset] at hnA hnB
  obtain ⟨b, hbS, hbA⟩ := hnA
  obtain ⟨a, haS, haB⟩ := hnB
  have haA : a ∈ A := (hcover haS).resolve_right haB
  have hbB : b ∈ B := (hcover hbS).resolve_left hbA
  have hKA : IsCompact (S0 x ∩ A) := (hcomp x).inter_right hA
  have hKB : IsCompact (S0 x ∩ B) := (hcomp x).inter_right hB
  have hdis : Disjoint (S0 x ∩ A) (S0 x ∩ B) := by
    rw [Set.disjoint_iff_inter_eq_empty, ← Set.subset_empty_iff, ← hdisj]
    rintro z ⟨⟨h1, h2⟩, h3, h4⟩
    exact ⟨h1, h2, h4⟩
  obtain ⟨NA, NB, hNA, hNB, hsA, hsB, hNN⟩ := SeparatedNhds.of_isCompact_isCompact hKA hKB hdis
  have hsub : S0 x ⊆ NA ∪ NB := by
    intro z hz
    rcases hcover hz with h | h
    · exact Or.inl (hsA ⟨hz, h⟩)
    · exact Or.inr (hsB ⟨hz, h⟩)
  obtain ⟨δ, hδ, hδN⟩ := hnbhd x (NA ∪ NB) (hNA.union hNB) hsub
  -- a point near each part
  have point : ∀ (N : Set Y), IsOpen N → ∀ c ∈ S0 x, c ∈ N →
      ∃ ν ∈ Set.Ioo 0 δ, ∃ x' ∈ Metric.ball x δ, S ν x' ∈ N := by
    intro N hN c hc hcN
    obtain ⟨xn, yn, hxn, hyn, hun⟩ := hb x c hc
    obtain ⟨n, hn1, hn2⟩ := ((hyn.eventually (hN.mem_nhds hcN)).and
      (hxn.eventually (Metric.ball_mem_nhds x hδ.1))).exists
    obtain ⟨δ', hδ', hN'⟩ := hnbhd (xn n) N hN (by rw [hun n]; simpa using hn1)
    refine ⟨min δ δ' / 2, ⟨by have := lt_min hδ.1 hδ'.1; positivity, ?_⟩, xn n, hn2, ?_⟩
    · have := lt_min hδ.1 hδ'.1; have := min_le_left δ δ'; linarith
    · refine hN' _ ⟨by have := lt_min hδ.1 hδ'.1; positivity, ?_⟩ _ (Metric.mem_ball_self hδ'.1)
      have := lt_min hδ.1 hδ'.1; have := min_le_right δ δ'; linarith
  have himg : IsPreconnected ((fun p : ℝ × X => S p.1 p.2) '' (Set.Ioo 0 δ ×ˢ Metric.ball x δ)) := by
    apply IsPreconnected.image
    · exact isPreconnected_Ioo.prod (hball x δ hδ.1).isPreconnected
    · refine hcont.mono (Set.prod_mono ?_ (Set.subset_univ _))
      exact Set.Ioo_subset_Ioo le_rfl hδ.2.le
  obtain ⟨ν1, h1, x1, hx1, hS1⟩ := point NA hNA a haS (hsA ⟨haS, haA⟩)
  obtain ⟨ν2, h2, x2, hx2, hS2⟩ := point NB hNB b hbS (hsB ⟨hbS, hbB⟩)
  obtain ⟨z, -, hzA, hzB⟩ := himg NA NB hNA hNB
    (by rintro _ ⟨⟨ν, x'⟩, ⟨h, h'⟩, rfl⟩; exact hδN ν h x' h')
    ⟨_, ⟨(ν1, x1), ⟨h1, hx1⟩, rfl⟩, hS1⟩ ⟨_, ⟨(ν2, x2), ⟨h2, hx2⟩, rfl⟩, hS2⟩
  exact Set.disjoint_left.1 hNN hzA hzB

/-- Theorem Q.27 (consequence) and Theorem E.143 (ii): an isolated solution of a connected set is the only one. -/
theorem Q_27_isolated {Y : Type*} [TopologicalSpace Y] [T1Space Y] (K U : Set Y) (hK : IsPreconnected K)
    (hU : IsOpen U) (y : Y) (hy : K ∩ U = {y}) : K = {y} := by
  have hyK : y ∈ K ∩ U := by rw [hy]; rfl
  ext z
  constructor
  · intro hz
    by_contra hne
    have hne' : z ≠ y := hne
    obtain ⟨w, hwK, hwU, hwne⟩ := hK U {y}ᶜ hU isOpen_compl_singleton
      (fun w _ => by
        by_cases h : w = y
        · exact Or.inl (h ▸ hyK.2)
        · exact Or.inr h) ⟨y, hyK⟩ ⟨z, hz, hne'⟩
    have : w ∈ K ∩ U := ⟨hwK, hwU⟩
    rw [hy] at this
    exact hwne this
  · rintro rfl
    exact hyK.1

/-- Theorem Q.17: probability of a new record under a drift d_j. -/
theorem Q_17 (n : ℕ) (p : Fin n → ℝ) (P : ℝ) (d : Fin n → ℝ) (hsum : ∑ j, p j + P ≤ 1)
    (hd : ∀ j, P ≤ p j + d j) :
    (n : ℝ) / (n + 1) - (∑ j, d j) / (n + 1) ≤ 1 - P := by
  have h : ∑ _j : Fin n, P ≤ ∑ j, (p j + d j) := sum_le_sum fun j _ => hd j
  rw [sum_add_distrib] at h
  simp at h
  have hn : (0 : ℝ) < n + 1 := by positivity
  rw [← sub_div, div_le_iff₀ hn]
  nlinarith

/-- Theorem H.47: the pressure measures the distance from the flow without inertia. -/
theorem H_47 {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (u v : V)
    (h : inner ℝ v (u - v) = 0) : ‖u - v‖ ^ 2 = ‖u‖ ^ 2 - ‖v‖ ^ 2 := by
  have h1 : ‖u‖ ^ 2 = ‖v + (u - v)‖ ^ 2 := by simp
  rw [h1, norm_add_sq_real, h]; ring

/-- Theorem H.49: another steady flow has at least the distance 1/(M C). -/
theorem H_49 (w M C : ℝ) (hw : 0 < w) (hM : 0 < M) (hC : 0 < C) (h : w ≤ M * C * w ^ 2) :
    1 / (M * C) ≤ w := by
  rw [div_le_iff₀ (by positivity)]
  by_contra hlt
  push_neg at hlt
  nlinarith [mul_lt_mul_of_pos_left hlt hw]

/-- Theorem E.131, step 1: the logarithm of the state forgets differences. -/
theorem E_131_step (a b : ℝ) : (Real.exp (-a) - Real.exp (-b)) * (a - b) ≤ 0 := by
  rcases le_total a b with h | h
  · have := Real.exp_le_exp.2 (neg_le_neg h)
    nlinarith
  · have := Real.exp_le_exp.2 (neg_le_neg h)
    nlinarith

/-- Theorem E.138 (i), key step: bounded slip rates keep the friction argument away from zero. -/
theorem E_138_step (θ s D V p : ℝ) (hD : 0 < D) (hV : 0 < V) (hs : 0 < s) (hsV : s ≤ V) (hp : 1 ≤ p)
    (h : D / 2 < θ * s) : (D / 2) ^ p * V ^ (1 - p) ≤ θ ^ p * s := by
  have hD2 : 0 < D / 2 := by positivity
  have hθ : 0 < θ := by
    by_contra hn
    push_neg at hn
    nlinarith [mul_nonpos_of_nonpos_of_nonneg hn hs.le]
  have h1 : θ ^ p * s = (θ * s) ^ p * s ^ (1 - p) := by
    rw [Real.mul_rpow hθ.le hs.le, mul_assoc, ← Real.rpow_add hs]
    norm_num
  rw [h1]
  refine mul_le_mul (Real.rpow_le_rpow hD2.le h.le (by linarith)) ?_ (by positivity) (by positivity)
  exact Real.rpow_le_rpow_of_nonpos hs hsV (by linarith)

/-- Theorem E.133, step 2: the minimum of two numbers is at most their geometric mean. -/
theorem E_133_step (K y : ℝ) (hK : 0 ≤ K) (hy : 0 ≤ y) : min K y ≤ Real.sqrt (K * y) := by
  apply Real.le_sqrt_of_sq_le
  rcases le_total K y with h | h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

/-- Theorem S.56: the two swollen states have equal energy and no driving force. -/
theorem S_56 : (let e := fun J : ℝ => (J - 1) ^ 2 * (J - 2) ^ 2; e 1 = e 2) ∧
    HasDerivAt (fun J : ℝ => (J - 1) ^ 2 * (J - 2) ^ 2) 0 1 ∧
    HasDerivAt (fun J : ℝ => (J - 1) ^ 2 * (J - 2) ^ 2) 0 2 := by
  have h : ∀ x : ℝ, HasDerivAt (fun J : ℝ => (J - 1) ^ 2 * (J - 2) ^ 2)
      (2 * (x - 1) * (x - 2) ^ 2 + (x - 1) ^ 2 * (2 * (x - 2))) x := by
    intro x
    have h1 := ((hasDerivAt_id x).sub_const 1).pow 2
    have h2 := ((hasDerivAt_id x).sub_const 2).pow 2
    convert h1.mul h2 using 1
    simp
  refine ⟨by norm_num, ?_, ?_⟩
  · simpa using h 1
  · simpa using h 2

/-- Theorem B.4: a varying flow needs at least the fan energy of the constant flow with the same mean. -/
theorem B_4 {n : ℕ} (hn : 0 < n) (q : Fin n → ℝ) (hq : ∀ i, 0 ≤ q i) :
    ((∑ i, q i) / n) ^ 3 ≤ (∑ i, q i ^ 3) / n := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have h := (convexOn_pow 3).map_sum_le (t := (univ : Finset (Fin n))) (w := fun _ => (1 : ℝ) / n)
    (p := q) (fun i _ => by positivity) (by simp [hn'.ne']) (fun i _ => hq i)
  simp only [smul_eq_mul, ← mul_sum] at h
  calc ((∑ i, q i) / n) ^ 3 = (1 / n * ∑ i, q i) ^ 3 := by ring
    _ ≤ 1 / n * ∑ i, q i ^ 3 := h
    _ = (∑ i, q i ^ 3) / n := by ring

/-- Theorem B.17: serial stages with a common bypass. -/
theorem B_17 (β : ℝ) (hβ : 0 ≤ β) (hβ1 : β ≤ 1) (n : ℕ) (p : Fin n → ℝ) (x : ℝ) (hx : x ≤ ∏ i, p i)
    (hp : 0 ≤ ∏ i, p i) : β + (1 - β) * x ≤ β + ∏ i, p i := by
  nlinarith [mul_le_mul_of_nonneg_left hx (sub_nonneg.2 hβ1), mul_nonneg hβ hp]

/-- Theorems B.5 and B.16: n trials without a failure are possible for every failure probability below one. -/
theorem B_5 (p : ℝ) (hp : p < 1) (n : ℕ) : 0 < (1 - p) ^ n := pow_pos (by linarith) n

/-- Theorem Q.20: an energy error changes the occupancy at most by the factor q. -/
theorem Q_20 (π x X : ℝ) (h0 : 0 < π) (h1 : π < 1) (hx : 0 < x) (hX : x ≤ X) :
    1 / (π + (1 - π) * X) ≤ (π / (π + (1 - π) * x)) / π := by
  have h2 : 0 < 1 - π := by linarith
  have a1 : 0 < π + (1 - π) * x := by positivity
  have e : (π / (π + (1 - π) * x)) / π = 1 / (π + (1 - π) * x) := by field_simp
  rw [e]
  apply one_div_le_one_div_of_le a1
  nlinarith [mul_le_mul_of_nonneg_left hX h2.le]

end ArchCivil
