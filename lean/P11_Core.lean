import Mathlib

/-!
Formal checks for Part 11 (Electrical and Electronic Engineering with AI).
* `sym_minimax`  : Theorem 11.20.7 (centrally symmetric uncertainty, every norm),
  in the sup-free form "the worst case at the centre is dominated by the worst case at any u".
* `interval_radius` : the coordinate identity used in Theorem 11.20.4,
  max(|a-u|,|b-u|) = r + |u-m| with m=(a+b)/2, r=(b-a)/2.
* `clip_lower`, `clip_attains` : the clipping step of Theorem 11.20.4.
-/

namespace P11

theorem sym_minimax {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (C : Set E) (c : E) (hC : ∀ e ∈ C, (2:ℝ) • c - e ∈ C) (u e : E) (he : e ∈ C) :
    ∃ e' ∈ C, ‖e - c‖ ≤ ‖e' - u‖ := by
  by_cases h : ‖e - c‖ ≤ ‖e - u‖
  · exact ⟨e, he, h⟩
  · refine ⟨(2:ℝ) • c - e, hC e he, ?_⟩
    push_neg at h
    have key : (2:ℝ) • (e - c) = (e - u) - ((2:ℝ) • c - e - u) := by
      simp only [smul_sub, two_smul]; abel
    have h2 : ‖(2:ℝ) • (e - c)‖ ≤ ‖e - u‖ + ‖(2:ℝ) • c - e - u‖ := by
      rw [key]; exact norm_sub_le _ _
    have h22 : ‖(2:ℝ)‖ = 2 := by norm_num
    rw [norm_smul, h22] at h2
    linarith

theorem interval_radius (a b u : ℝ) (hab : a ≤ b) :
    max |a - u| |b - u| = (b - a) / 2 + |u - (a + b) / 2| := by
  rcases abs_cases (a - u) with ⟨h1, _⟩ | ⟨h1, _⟩ <;>
  rcases abs_cases (b - u) with ⟨h2, _⟩ | ⟨h2, _⟩ <;>
  rcases abs_cases (u - (a + b) / 2) with ⟨h3, _⟩ | ⟨h3, _⟩ <;>
  rw [h1, h2, h3] <;>
  simp only [max_def] <;>
  split_ifs <;>
  linarith

theorem clip_lower (m U t : ℝ) (ht : |t| ≤ U) :
    max (|m| - U) 0 ≤ |t - m| := by
  have ht' := abs_le.mp ht
  rcases abs_cases m with ⟨hm, _⟩ | ⟨hm, _⟩ <;>
  rcases abs_cases (t - m) with ⟨h1, _⟩ | ⟨h1, _⟩ <;>
  rw [hm, h1] <;>
  simp only [max_def] <;>
  split_ifs <;>
  linarith [ht'.1, ht'.2]

theorem clip_attains (m U : ℝ) (hU : 0 ≤ U) :
    |max (-U) (min U m) - m| = max (|m| - U) 0 ∧ |max (-U) (min U m)| ≤ U := by
  constructor
  · rcases le_total m U with h | h <;> rcases le_total (-U) m with h' | h'
    · rw [min_eq_right h, max_eq_right h', sub_self, abs_zero]
      rcases abs_cases m with ⟨hm, _⟩ | ⟨hm, _⟩ <;> rw [hm] <;>
        simp only [max_def] <;> split_ifs <;> linarith
    · rw [min_eq_right h, max_eq_left h']
      rcases abs_cases m with ⟨hm, _⟩ | ⟨hm, _⟩ <;>
      rcases abs_cases (-U - m) with ⟨h1, _⟩ | ⟨h1, _⟩ <;> rw [hm, h1] <;>
        simp only [max_def] <;> split_ifs <;> linarith
    · rw [min_eq_left h, max_eq_right (by linarith)]
      rcases abs_cases m with ⟨hm, _⟩ | ⟨hm, _⟩ <;>
      rcases abs_cases (U - m) with ⟨h1, _⟩ | ⟨h1, _⟩ <;> rw [hm, h1] <;>
        simp only [max_def] <;> split_ifs <;> linarith
    · have h0 : U = 0 := by linarith
      have hm0 : m = 0 := by linarith
      subst h0; subst hm0; simp
  · rw [abs_le]
    constructor
    · exact le_max_left _ _
    · exact max_le (by linarith) (min_le_left _ _)


theorem between_le (a b e t : ℝ) (h1 : a ≤ e) (h2 : e ≤ b) :
    |e - t| ≤ max |a - t| |b - t| := by
  rcases abs_cases (e - t) with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h]
  · calc e - t ≤ b - t := by linarith
      _ ≤ |b - t| := le_abs_self _
      _ ≤ _ := le_max_right _ _
  · calc -(e - t) ≤ -(a - t) := by linarith
      _ ≤ |a - t| := neg_le_abs _
      _ ≤ _ := le_max_left _ _

theorem coord_upper (a b e U : ℝ) (hU : 0 ≤ U) (h1 : a ≤ e) (h2 : e ≤ b) :
    |e - max (-U) (min U ((a + b) / 2))| ≤ (b - a) / 2 + max (|(a + b) / 2| - U) 0 := by
  have hab : a ≤ b := le_trans h1 h2
  have k1 := between_le a b e (max (-U) (min U ((a + b) / 2))) h1 h2
  rw [interval_radius a b _ hab] at k1
  have k2 := (clip_attains ((a + b) / 2) U hU).1
  linarith

theorem coord_lower (a b u U : ℝ) (hab : a ≤ b) (hu : |u| ≤ U) :
    (b - a) / 2 + max (|(a + b) / 2| - U) 0 ≤ max |a - u| |b - u| := by
  rw [interval_radius a b u hab]
  have := clip_lower ((a + b) / 2) U u hu
  linarith

/-- Theorem 11.20.4, coordinate form: the clipped midpoint meets the bound r_i + δ_i
for every e in C (upper bound), and no admissible command beats it in any coordinate
(lower bound). Weighted maximum residuals follow by multiplying by w_i ≥ 0. -/
theorem minimax_uniform {n : ℕ} (C : Set (Fin n → ℝ)) (a b U : Fin n → ℝ)
    (hU : ∀ i, 0 ≤ U i)
    (hbox : ∀ e ∈ C, ∀ i, a i ≤ e i ∧ e i ≤ b i)
    (ha : ∀ i, ∃ e ∈ C, e i = a i) (hb : ∀ i, ∃ e ∈ C, e i = b i) :
    (∀ e ∈ C, ∀ i, |e i - max (-U i) (min (U i) ((a i + b i) / 2))|
        ≤ (b i - a i) / 2 + max (|(a i + b i) / 2| - U i) 0) ∧
    (∀ u : Fin n → ℝ, (∀ i, |u i| ≤ U i) → ∀ i, ∃ e ∈ C,
        (b i - a i) / 2 + max (|(a i + b i) / 2| - U i) 0 ≤ |e i - u i|) := by
  constructor
  · intro e he i
    exact coord_upper _ _ _ _ (hU i) (hbox e he i).1 (hbox e he i).2
  · intro u hu i
    obtain ⟨ea, hea, hea'⟩ := ha i
    obtain ⟨eb, heb, heb'⟩ := hb i
    have hab : a i ≤ b i := by
      have := hbox ea hea i
      linarith [this.1, this.2]
    have k := coord_lower (a i) (b i) (u i) (U i) hab (hu i)
    rcases le_total |a i - u i| |b i - u i| with h | h
    · refine ⟨eb, heb, ?_⟩
      rw [heb']
      exact k.trans (max_eq_right h).le
    · refine ⟨ea, hea, ?_⟩
      rw [hea']
      exact k.trans (max_eq_left h).le

end P11
