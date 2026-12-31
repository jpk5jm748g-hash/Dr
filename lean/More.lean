import Mathlib
open Finset
namespace ArchCivil

/-- Theorem B.1: a steady target holds exactly from the stated air flow on. -/
theorem B_1 (b C Q0 k V η Q : ℝ) (hC : 0 < C) (hη : 0 < η) (hL : 0 < Q0 + Q * η + k * V) :
    b / (Q0 + Q * η + k * V) ≤ C ↔ (b / C - Q0 - k * V) / η ≤ Q := by
  rw [div_le_iff₀ hL, div_le_iff₀ hη]
  constructor
  · intro h
    have : b / C ≤ Q0 + Q * η + k * V := by rw [div_le_iff₀ hC]; linarith
    linarith
  · intro h
    have : b / C ≤ Q0 + Q * η + k * V := by linarith
    rw [div_le_iff₀ hC] at this; linarith

/-- Theorem C.9: work of the ground against the damper of one floor. -/
theorem C_9 (c v a : ℝ) (hc : 0 < c) : -c * v ^ 2 - v * a ≤ a ^ 2 / (4 * c) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (2 * c * v + a)]

/-- Proposition C.15: work inequality of the clipped damper. -/
theorem C_15 (θ p v d C : ℝ) (hθ : 0 < θ) (hd : 0 < d) (hp : |p| ≤ θ * C) :
    p * v - θ * min (d * v ^ 2) (C * |v|) ≤ p ^ 2 / (4 * θ * d) := by
  have hpos : 0 < 4 * θ * d := by positivity
  rcases le_total (d * v ^ 2) (C * |v|) with h | h
  · rw [min_eq_left h, le_div_iff₀ hpos]
    nlinarith [sq_nonneg (p - 2 * θ * d * v)]
  · rw [min_eq_right h]
    have h1 : p * v ≤ |p| * |v| := by rw [← abs_mul]; exact le_abs_self _
    have h2 : |p| * |v| ≤ θ * C * |v| := mul_le_mul_of_nonneg_right hp (abs_nonneg v)
    have h3 : 0 ≤ p ^ 2 / (4 * θ * d) := by positivity
    linarith [mul_assoc θ C |v|]

/-- Theorem A.20: the cost of heat changes at most by the steeper slope. -/
theorem A_20 (ah ac q δ : ℝ) (h1 : 0 ≤ ah) (h2 : 0 ≤ ac) :
    ah * max q 0 + ac * max (-q) 0 - (ah * max δ 0 + ac * max (-δ) 0) ≤
      ah * max (q - δ) 0 + ac * max (-(q - δ)) 0 := by
  have a1 : max q 0 ≤ max (q - δ) 0 + max δ 0 := by
    apply max_le
    · linarith [le_max_left (q - δ) 0, le_max_left δ 0]
    · linarith [le_max_right (q - δ) 0, le_max_right δ 0]
  have a2 : max (-q) 0 ≤ max (-(q - δ)) 0 + max (-δ) 0 := by
    apply max_le
    · linarith [le_max_left (-(q - δ)) 0, le_max_left (-δ) 0]
    · linarith [le_max_right (-(q - δ)) 0, le_max_right (-δ) 0]
  nlinarith [mul_le_mul_of_nonneg_left a1 h1, mul_le_mul_of_nonneg_left a2 h2]

/-- Theorem S.9: occupancy after j repair cycles. -/
theorem S_9 (A ρ : ℝ) (p : ℕ → ℝ) (hρ : ρ ≠ 1) (h : ∀ j, p (j + 1) = A + ρ * p j) (j : ℕ) :
    p j - A / (1 - ρ) = ρ ^ j * (p 0 - A / (1 - ρ)) := by
  have hne : 1 - ρ ≠ 0 := sub_ne_zero.2 (Ne.symm hρ)
  induction j with
  | zero => simp
  | succ j ih =>
    have e : p (j + 1) - A / (1 - ρ) = ρ * (p j - A / (1 - ρ)) := by
      rw [h]; field_simp; ring
    rw [e, ih]; ring

/-- Theorem S.9: a finite reserve allows finitely many cycles. -/
theorem S_9_life (B l : ℝ) (hl : 0 < l) (n : ℕ) (h : n * l ≤ B) : (n : ℤ) ≤ ⌊B / l⌋ := by
  rw [Int.le_floor, le_div_iff₀ hl]
  exact_mod_cast h

/-- Theorem S.30: full recovery of the crosslinks exactly under Hall's condition. -/
theorem S_30 {L R : Type*} [DecidableEq R] (N : L → Finset R) :
    (∀ U : Finset L, U.card ≤ (U.biUnion N).card) ↔
      ∃ f : L → R, Function.Injective f ∧ ∀ x, f x ∈ N x :=
  Finset.all_card_le_biUnion_card_iff_exists_injective N

/-- Theorem E.14: the cascade grows and stays inside every closed set that contains the seed. -/
theorem E_14 {ι : Type*} (F : Set ι → Set ι) (hF : Monotone F) (S0 T : Set ι) (hT : S0 ⊆ T) (hFT : F T ⊆ T)
    (S : ℕ → Set ι) (h0 : S 0 = S0) (hs : ∀ r, S (r + 1) = S r ∪ F (S r)) :
    Monotone S ∧ ∀ r, S r ⊆ T := by
  constructor
  · exact monotone_nat_of_le_succ fun r => by rw [hs]; exact Set.subset_union_left
  · intro r
    induction r with
    | zero => rw [h0]; exact hT
    | succ r ih => rw [hs]; exact Set.union_subset ih ((hF ih).trans hFT)

/-- Theorem S.5: the solute needed for a target occupancy grows with the target. -/
theorem S_5 (n q h1 h2 : ℝ) (hn : 0 ≤ n) (hq : 0 ≤ q) (h : h1 ≤ h2) (h2' : h2 < 1) :
    n * h1 + q * (h1 / (1 - h1)) ≤ n * h2 + q * (h2 / (1 - h2)) := by
  have a : h1 / (1 - h1) ≤ h2 / (1 - h2) := by
    rw [div_le_div_iff₀ (by linarith) (by linarith)]; nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h hn, mul_le_mul_of_nonneg_left a hq]

/-- Theorems F.1 and F.5, one port: no control takes more than f²/(8r). -/
theorem F_5_port (f u r : ℝ) (hr : 0 < r) : f * u / 2 - r * u ^ 2 / 2 ≤ f ^ 2 / (8 * r) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (f - 2 * r * u)]

/-- Theorem F.28 and Result 7.2, energy step: energy that only falls stays below its first value. -/
theorem F_28 (E : ℕ → ℝ) (h : ∀ n, E (n + 1) ≤ E n) (n : ℕ) : E n ≤ E 0 :=
  antitone_nat_of_succ_le h (Nat.zero_le n)

/-- Theorem G.36: a store with a shortfall s of the inflow in n steps loses at most n s. -/
theorem G_36 (x y I s : ℕ → ℝ) (d : ℕ → ℝ) (h0 : x 0 = y 0) (hx : ∀ k, x (k + 1) = x k + I k - d k)
    (hy : ∀ k, y (k + 1) = y k + (I k - s k) - d k) (n : ℕ) : y n = x n - ∑ k ∈ range n, s k := by
  induction n with
  | zero => simp [h0]
  | succ n ih => rw [hx, hy, ih, sum_range_succ]; ring

/-- Theorem E.135, step: a function that is concave and zero at zero stays nonnegative up to a nonnegative value. -/
theorem E_135_step (f : ℝ → ℝ) (m : ℝ) (hm : 0 < m) (hf : ConcaveOn ℝ (Set.Icc 0 m) f) (h0 : f 0 = 0)
    (h1 : 0 ≤ f m) (x : ℝ) (hx : x ∈ Set.Icc 0 m) : 0 ≤ f x := by
  have h := hf.2 (Set.left_mem_Icc.2 hm.le) (Set.right_mem_Icc.2 hm.le)
    (show (0 : ℝ) ≤ 1 - x / m by rw [sub_nonneg, div_le_one hm]; exact hx.2)
    (show (0 : ℝ) ≤ x / m from div_nonneg hx.1 hm.le) (by ring)
  simp only [smul_eq_mul, mul_zero, zero_add, h0] at h
  rw [div_mul_cancel₀ x hm.ne'] at h
  exact (mul_nonneg (div_nonneg hx.1 hm.le) h1).trans h

/-- Theorem S.51, step 3: after an event the new crack has no further energy to release. -/
theorem S_51_step {K : Type*} (E : K → ℝ) (D : K → K → ℝ) (tri : ∀ a b c, D a c ≤ D a b + D b c)
    (K0 K1 : K) (hmin : ∀ K', E K1 + D K0 K1 ≤ E K' + D K0 K') (K2 : K) : E K1 ≤ E K2 + D K1 K2 := by
  linarith [hmin K2, tri K0 K1 K2]

/-- Theorem S.51: finitely many events, each separated by the time e0/(2L). -/
theorem S_51_events (T e0 L : ℝ) (he : 0 < e0) (hL : 0 < L) (n : ℕ) (h : n * (e0 / (2 * L)) ≤ T) :
    (n : ℝ) ≤ 2 * L * T / e0 := by
  rw [le_div_iff₀ he]
  have h1 : (n : ℝ) * (e0 / (2 * L)) * (2 * L) = n * e0 := by field_simp
  nlinarith [mul_le_mul_of_nonneg_right h (by positivity : (0 : ℝ) ≤ 2 * L)]

/-- Theorem U.8 (iii): a common store needs no more volume than two separate ones. -/
theorem U_8_iii (D1 D2 : ℝ → ℝ) (r1 r2 V1 V2 : ℝ) (h1 : ∀ t, D1 t - r1 * t ≤ V1) (h2 : ∀ t, D2 t - r2 * t ≤ V2) :
    ∀ t, (D1 t + D2 t) - (r1 + r2) * t ≤ V1 + V2 := fun t => by linarith [h1 t, h2 t]

/-- Theorem U.6 (i): k+1 points at mutual distance R leave no k centres with radius below R/2. -/
theorem U_6 {P : Type*} [PseudoMetricSpace P] (k : ℕ) (x : Fin (k + 1) → P) (c : Fin k → P) (R r : ℝ)
    (hx : ∀ i j, i ≠ j → R ≤ dist (x i) (x j)) (hc : ∀ i, ∃ a, dist (x i) (c a) ≤ r) : R ≤ 2 * r := by
  choose a ha using hc
  obtain ⟨i, j, hij, hEq⟩ := Fintype.exists_ne_map_eq_of_card_lt a (by simp)
  have h1 := hx i j hij
  have h2 := dist_triangle_right (x i) (x j) (c (a i))
  have h3 := ha i
  have h4 := ha j
  rw [← hEq] at h4
  linarith

/-- Theorem U.43 in steps: a contracting model forgets its start and keeps the error e/(1-q). -/
theorem U_43 (x : ℕ → ℝ) (q e : ℝ) (hq : 0 ≤ q) (hq1 : q < 1) (h : ∀ n, x (n + 1) ≤ q * x n + e) (n : ℕ) :
    x n ≤ q ^ n * (x 0 - e / (1 - q)) + e / (1 - q) := by
  have hp : 0 < 1 - q := by linarith
  induction n with
  | zero => simp
  | succ n ih =>
    have e1 : q * (e / (1 - q)) + e = e / (1 - q) := by field_simp; ring
    have := mul_le_mul_of_nonneg_left ih hq
    calc x (n + 1) ≤ q * x n + e := h n
      _ ≤ q * (q ^ n * (x 0 - e / (1 - q)) + e / (1 - q)) + e := by linarith
      _ = q ^ (n + 1) * (x 0 - e / (1 - q)) + (q * (e / (1 - q)) + e) := by ring
      _ = _ := by rw [e1]

/-- Theorem Q.15, step: the Lipschitz constant of asinh friction in the logarithm of the state. -/
theorem Q_15_mono (T1 T2 s1 s2 : ℝ) (α c : ℝ) (hα : 0 ≤ α) (hc : 0 ≤ c)
    (h1 : T1 = α * Real.arsinh (c * s1)) (h2 : T2 = α * Real.arsinh (c * s2)) :
    0 ≤ (T1 - T2) * (s1 - s2) := by
  subst h1 h2
  rcases le_total s1 s2 with h | h
  · have := Real.arsinh_le_arsinh.2 (mul_le_mul_of_nonneg_left h hc)
    nlinarith [mul_le_mul_of_nonneg_left this hα]
  · have := Real.arsinh_le_arsinh.2 (mul_le_mul_of_nonneg_left h hc)
    nlinarith [mul_le_mul_of_nonneg_left this hα]

/-- Theorem D.38, step (energy): for a truss the material volume is bounded by force times length over stress. -/
theorem D_38_step {n : ℕ} (F l A : Fin n → ℝ) (σ : ℝ) (hσ : 0 < σ) (hl : ∀ i, 0 ≤ l i)
    (h : ∀ i, F i ≤ σ * A i) : (∑ i, F i * l i) / σ ≤ ∑ i, A i * l i := by
  rw [div_le_iff₀ hσ, sum_mul]
  exact sum_le_sum fun i _ => by nlinarith [mul_le_mul_of_nonneg_right (h i) (hl i)]

/-- Theorem H.42 and H.45: mean residence time is volume over flow, whatever the pattern. -/
theorem H_45_mean {n : ℕ} (q τ : Fin n → ℝ) (V Q : ℝ) (hV : ∑ i, q i * τ i = V)
    (hq : ∑ i, q i = Q) : (∑ i, q i * τ i) / ∑ i, q i = V / Q := by rw [hV, hq]

/-- Theorem U.3 (iii): a schedule without idle crews ends within 2 - 1/m of the best. -/
theorem U_3_iii (T Topt W P : ℝ) (m : ℕ) (hm : 1 ≤ m) (hW : W ≤ m * Topt) (hP : P ≤ Topt) (hT : m * T ≤ W + (m - 1) * P) :
    T ≤ (2 - 1 / m) * Topt := by
  have hm' : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have h0 : (0 : ℝ) < m := by linarith
  have : (m : ℝ) * T ≤ m * ((2 - 1 / m) * Topt) := by
    have e : (m : ℝ) * ((2 - 1 / m) * Topt) = m * Topt + (m - 1) * Topt := by field_simp; ring
    rw [e]
    nlinarith [mul_le_mul_of_nonneg_left hP (by linarith : (0 : ℝ) ≤ (m : ℝ) - 1)]
  exact le_of_mul_le_mul_left this h0

end ArchCivil
