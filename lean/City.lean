import Mathlib
open Finset
namespace ArchCivil

/-- Theorem U.2: the price p bounds the loss of service of every damage d. -/
theorem U_2 {n : ℕ} (A : Fin n → Fin n → ℝ) (y d c p : Fin n → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hy : ∀ i, y i ≤ d i + ∑ j, A i j * y j) (hpe : ∀ j, p j = c j + ∑ i, A i j * p i) :
    ∑ i, c i * y i ≤ ∑ i, p i * d i := by
  have h1 : ∑ i, p i * y i ≤ ∑ i, p i * (d i + ∑ j, A i j * y j) :=
    sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hy i) (hp i)
  have h2 : ∑ i, p i * (∑ j, A i j * y j) = ∑ j, (∑ i, A i j * p i) * y j := by
    simp_rw [mul_sum, sum_mul]
    rw [sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring
  have h3 : ∑ j, p j * y j = ∑ j, c j * y j + ∑ j, (∑ i, A i j * p i) * y j := by
    rw [← sum_add_distrib]
    exact sum_congr rfl fun j _ => by conv_lhs => rw [hpe j]; ring
  have h4 : ∑ i, p i * (d i + ∑ j, A i j * y j) = ∑ i, p i * d i + ∑ i, p i * (∑ j, A i j * y j) := by
    rw [← sum_add_distrib]; exact sum_congr rfl fun i _ => by ring
  linarith

/-- Theorem U.3 (i), exchange of two neighbours: the job with the larger w/t goes first. -/
theorem U_3_exchange (T wi wj ti tj : ℝ) (hti : 0 < ti) (htj : 0 < tj) (h : wj / tj ≤ wi / ti) :
    wi * (T + ti) + wj * (T + ti + tj) ≤ wj * (T + tj) + wi * (T + tj + ti) := by
  rw [div_le_div_iff₀ htj hti] at h
  linarith

/-- Theorem U.3 (ii): the order that is best for the estimate loses at most the factor ρ². -/
theorem U_3_ratio (Cpt Cpe Cse Cst ρ : ℝ) (hρ : 0 ≤ ρ) (h1 : Cpt ≤ ρ * Cpe) (h2 : Cpe ≤ Cse)
    (h3 : Cse ≤ ρ * Cst) : Cpt ≤ ρ ^ 2 * Cst := by
  nlinarith [mul_le_mul_of_nonneg_left h2 hρ, mul_le_mul_of_nonneg_left h3 hρ]

/-- Theorem U.5: the capped allocation has the least sum of f over all allocations, f convex and differentiable. -/
theorem U_5 {n : ℕ} (d y : Fin n → ℝ) (l : ℝ) (f f' : ℝ → ℝ)
    (hf : ∀ a b, f a + f' a * (b - a) ≤ f b) (hf' : Monotone f')
    (hy : ∀ i, y i ≤ d i) (hsum : ∑ i, y i = ∑ i, min (d i) l) :
    ∑ i, f (min (d i) l) ≤ ∑ i, f (y i) := by
  have h1 : ∀ i, f (min (d i) l) + f' l * (y i - min (d i) l) ≤ f (y i) := by
    intro i
    have h := hf (min (d i) l) (y i)
    rcases le_total (d i) l with hd | hd
    · rw [min_eq_left hd] at h ⊢
      have := hf' hd
      nlinarith [mul_nonneg (sub_nonneg.2 this) (sub_nonneg.2 (hy i))]
    · rw [min_eq_right hd] at h ⊢; exact h
  have h2 := sum_le_sum fun i (_ : i ∈ univ) => h1 i
  rw [sum_add_distrib, ← mul_sum, sum_sub_distrib, hsum] at h2
  linarith

/-- Theorem U.5: no allocation with the same sum has a smaller greatest share. -/
theorem U_5_max {n : ℕ} (d y : Fin n → ℝ) (l M : ℝ) (hy : ∀ i, y i ≤ d i)
    (hsum : ∑ i, y i = ∑ i, min (d i) l) (hM : ∀ i, y i ≤ M) (hex : ∃ i, l ≤ d i) : l ≤ M := by
  by_contra hlt
  push_neg at hlt
  have hle : ∀ i, y i ≤ min (d i) l := fun i => le_min (hy i) ((hM i).trans hlt.le)
  obtain ⟨k, hk⟩ := hex
  have : ∑ i, y i < ∑ i, min (d i) l :=
    sum_lt_sum (fun i _ => hle i) ⟨k, mem_univ k, by rw [min_eq_right hk]; exact (hM k).trans_lt hlt⟩
  linarith

/-- Theorem U.10: the alternating sum of the reflections never exceeds the velocity removed. -/
theorem U_10 (a : ℕ → ℝ) (ha : Antitone a) (h0 : ∀ k, 0 ≤ a k) (n : ℕ) :
    |∑ k ∈ range n, (-1 : ℝ) ^ k * (a k - a (k + 1))| ≤ a 0 := by
  calc |∑ k ∈ range n, (-1 : ℝ) ^ k * (a k - a (k + 1))|
      ≤ ∑ k ∈ range n, |(-1 : ℝ) ^ k * (a k - a (k + 1))| := abs_sum_le_sum_abs _ _
    _ = ∑ k ∈ range n, (a k - a (k + 1)) := by
        refine sum_congr rfl fun k _ => ?_
        rw [abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul,
          abs_of_nonneg (sub_nonneg.2 (ha (Nat.le_succ k)))]
    _ = a 0 - a n := sum_range_sub' a n
    _ ≤ a 0 := by linarith [h0 n]

/-- Proposition U.22: the same freight on axles of half the load does 2^(m-1) times less damage. -/
theorem U_22 (F P c : ℝ) (m : ℕ) (hP : P ≠ 0) :
    F / (P / 2) * (c * (P / 2) ^ (m + 1)) = F / P * (c * P ^ (m + 1)) / 2 ^ m := by
  have h2 : (P / 2) ^ (m + 1) = P ^ (m + 1) / (2 ^ m * 2) := by rw [div_pow, pow_succ 2 m]
  rw [h2]
  have h3 : (2 : ℝ) ^ m ≠ 0 := by positivity
  field_simp

/-- Theorem U.23: the expected number of infections is largest for even doses. -/
theorem U_23 {n : ℕ} (hn : 0 < n) (D : Fin n → ℝ) :
    ∑ i, (1 - Real.exp (-D i)) ≤ n * (1 - Real.exp (-((∑ i, D i) / n))) := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have h := convexOn_exp.map_sum_le (t := (univ : Finset (Fin n))) (w := fun _ => (1 : ℝ) / n)
    (p := fun i => -D i) (fun i _ => by positivity) (by simp [hn'.ne']) (fun i _ => Set.mem_univ _)
  simp only [smul_eq_mul, ← mul_sum, sum_neg_distrib] at h
  have e : 1 / (n : ℝ) * -∑ i, D i = -((∑ i, D i) / n) := by ring
  rw [e] at h
  have h2 : (n : ℝ) * Real.exp (-((∑ i, D i) / n)) ≤ ∑ i, Real.exp (-D i) := by
    have := mul_le_mul_of_nonneg_left h hn'.le
    rwa [← mul_assoc, mul_one_div_cancel hn'.ne', one_mul] at this
  simp only [sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one]
  linarith

/-- Theorem U.39: a replacement whose first emission is at least s0/g never pays back. -/
theorem U_39 (E0 s0 g t : ℝ) (hg : 0 < g) (hs : 0 < s0) (h : s0 / g ≤ E0) :
    s0 * (1 - Real.exp (-(g * t))) / g < E0 := by
  refine lt_of_lt_of_le ?_ h
  apply div_lt_div_of_pos_right _ hg
  nlinarith [Real.exp_pos (-(g * t))]

/-- Proposition U.42: more stiffness, less displacement energy (any space, symmetric forms). -/
theorem U_42 {V : Type*} [AddCommGroup V] [Module ℝ V] (B₁ B₂ : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (f : V →ₗ[ℝ] ℝ)
    (u₁ u₂ : V) (hs : ∀ x y, B₁ x y = B₁ y x) (hp : ∀ x, 0 ≤ B₁ x x) (hle : ∀ x, B₁ x x ≤ B₂ x x)
    (h₁ : ∀ x, B₁ u₁ x = f x) (h₂ : ∀ x, B₂ u₂ x = f x) : f u₂ ≤ f u₁ := by
  have h := hp (u₁ - u₂)
  simp only [map_sub, LinearMap.sub_apply] at h
  rw [h₁, h₁, hs u₂ u₁, h₁] at h
  have h3 := hle u₂
  rw [h₂] at h3
  linarith

/-- Proposition U.54: protection works exactly if it meets every dangerous set. -/
theorem U_54 {ι : Type*} [DecidableEq ι] (L : Finset ι → ℝ) (θ : ℝ) (k : ℕ) (Q : Finset ι) :
    (∀ F : Finset ι, F.card ≤ k → Disjoint F Q → L F ≤ θ) ↔
      ∀ F : Finset ι, F.card ≤ k → θ < L F → (F ∩ Q).Nonempty := by
  constructor
  · intro h F hF hL
    by_contra hne
    rw [not_nonempty_iff_eq_empty, ← disjoint_iff_inter_eq_empty] at hne
    exact absurd (h F hF hne) (not_le.2 hL)
  · intro h F hF hd
    by_contra hL
    have := h F hF (not_le.1 hL)
    rw [disjoint_iff_inter_eq_empty] at hd
    simp [hd] at this

/-- Theorem U.59 (i): after the loss of one of n+1 units the others carry S/n. -/
theorem U_59_load (S : ℝ) (n : ℕ) (hn : 0 < n) :
    S / (n + 1) + S / (n + 1) / n = S / n := by
  have : (0 : ℝ) < n := by exact_mod_cast hn
  field_simp

/-- Theorem U.60: anchor force from the moment about the edge that stays down. -/
theorem U_60 (W ah av a' v' h b N : ℝ) (hW : 0 < W) (hb : 0 < b) (hh : 0 ≤ h) (ha : a' ≤ ah) (hv : v' ≤ av)
    (hmom : N * b = W * a' * h - W * (1 - v') * (b / 2)) :
    N ≤ W * max 0 (ah * h / b - (1 - av) / 2) := by
  have h1 : N = W * (a' * h / b - (1 - v') / 2) := by field_simp; linarith
  rw [h1]
  refine mul_le_mul_of_nonneg_left (le_trans ?_ (le_max_right _ _)) hW.le
  have : a' * h / b ≤ ah * h / b := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right ha hh) hb.le
  linarith

/-- Theorem U.61: two programs without common columns are solved separately. -/
theorem U_61 {X Y : Type*} (A : Set X) (B : Set Y) (f : X → ℝ) (g : Y → ℝ) (a b : ℝ)
    (ha : IsGreatest (f '' A) a) (hb : IsGreatest (g '' B) b) :
    IsGreatest ((fun p : X × Y => f p.1 + g p.2) '' (A ×ˢ B)) (a + b) := by
  obtain ⟨⟨x, hx, rfl⟩, ha'⟩ := ha
  obtain ⟨⟨y, hy, rfl⟩, hb'⟩ := hb
  refine ⟨⟨(x, y), ⟨hx, hy⟩, rfl⟩, ?_⟩
  rintro _ ⟨⟨u, v⟩, ⟨hu, hv⟩, rfl⟩
  exact add_le_add (ha' ⟨u, hu, rfl⟩) (hb' ⟨v, hv, rfl⟩)

/-- Proposition U.63: head loss is unchanged if flows and pipe constants are scaled together. -/
theorem U_63_head (K f s : ℝ) (hs : 0 < s) :
    K / s ^ (1.852 : ℝ) * (s * f) * |s * f| ^ (0.852 : ℝ) = K * f * |f| ^ (0.852 : ℝ) := by
  rw [abs_mul, abs_of_pos hs, Real.mul_rpow hs.le (abs_nonneg f)]
  have h : s ^ (1.852 : ℝ) = s * s ^ (0.852 : ℝ) := by
    rw [show (1.852 : ℝ) = 1 + 0.852 by norm_num, Real.rpow_add hs, Real.rpow_one]
  have h2 : 0 < s ^ (0.852 : ℝ) := Real.rpow_pos_of_pos hs _
  rw [h]; field_simp

/-- Proposition U.63: the currents after a change of demand and voltage. -/
theorem U_63_current (P U U' s : ℝ) (hU : U ≠ 0) (hU' : U' ≠ 0) :
    s * P / (Real.sqrt 3 * U') = s * U / U' * (P / (Real.sqrt 3 * U)) := by
  have : Real.sqrt 3 ≠ 0 := by positivity
  field_simp

/-- Theorem G.37 (i): the ring of five tees stays connected without any one tee. -/
theorem G_37_node : ∀ v : Fin 5,
    ((SimpleGraph.cycleGraph 5).induce {w | w ≠ v}).Preconnected := by
  decide +kernel

/-- Theorem G.37 (i): the ring stays connected without any one length of pipe. -/
theorem G_37_edge : ∀ v : Fin 5,
    ((SimpleGraph.cycleGraph 5).deleteEdges {s(v, v + 1)}).Preconnected := by
  decide +kernel

end ArchCivil
