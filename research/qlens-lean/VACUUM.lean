import Mathlib
/-! Machine-checked core steps of Sections 100.1, 104.11 and 104.12 of the Q-LENS paper. -/
namespace QVAC
open Matrix
open scoped ComplexOrder

/-- Theorem 104.18, Step 1: for an isometry `V` the defect `Φ(AᴴA) - Φ(A)ᴴΦ(A)` is a square. -/
theorem schwarz_defect {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (V : Matrix m n ℂ) (A : Matrix m m ℂ) (hV : Vᴴ * V = 1) :
    Vᴴ * (Aᴴ * A) * V - (Vᴴ * A * V)ᴴ * (Vᴴ * A * V) =
      (A * V - V * (Vᴴ * A * V))ᴴ * (A * V - V * (Vᴴ * A * V)) := by
  have e1 : (Vᴴ * A * V)ᴴ = Vᴴ * Aᴴ * V := by
    simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  have e2 : (A * V - V * (Vᴴ * A * V))ᴴ = Vᴴ * Aᴴ - Vᴴ * Aᴴ * V * Vᴴ := by
    simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_sub, Matrix.mul_assoc]
  rw [e1, e2]
  have h : Vᴴ * Aᴴ * V * Vᴴ * (V * (Vᴴ * A * V)) = Vᴴ * Aᴴ * V * (Vᴴ * A * V) := by
    calc _ = Vᴴ * Aᴴ * V * (Vᴴ * V) * (Vᴴ * A * V) := by simp only [Matrix.mul_assoc]
      _ = _ := by rw [hV, Matrix.mul_one]
  rw [Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, h]
  simp only [Matrix.mul_assoc]
  abel

/-- hence it is positive semidefinite. -/
theorem schwarz_pos {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (V : Matrix m n ℂ) (A : Matrix m m ℂ) (hV : Vᴴ * V = 1) :
    (Vᴴ * (Aᴴ * A) * V - (Vᴴ * A * V)ᴴ * (Vᴴ * A * V)).PosSemidef := by
  rw [schwarz_defect V A hV]; exact Matrix.posSemidef_conjTranspose_mul_self _

/-- Theorem on vacuum films (b): one bound for all times (finite sums). -/
theorem film_bound {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (D e : ι → ℂ) (δ : ℝ) (hδ : 0 ≤ δ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) (he : ∀ i, ‖e i‖ = 1)
    (hD : ∀ i, ‖D i‖ ≤ δ * (Real.sqrt (a i) * Real.sqrt (b i))) :
    ‖∑ i ∈ s, D i * e i‖ ≤ δ * (Real.sqrt (∑ i ∈ s, a i) * Real.sqrt (∑ i ∈ s, b i)) := by
  calc ‖∑ i ∈ s, D i * e i‖ ≤ ∑ i ∈ s, ‖D i * e i‖ := norm_sum_le _ _
    _ ≤ ∑ i ∈ s, δ * (Real.sqrt (a i) * Real.sqrt (b i)) := by
        apply Finset.sum_le_sum; intro i _; rw [norm_mul, he, mul_one]; exact hD i
    _ = δ * ∑ i ∈ s, Real.sqrt (a i) * Real.sqrt (b i) := by rw [Finset.mul_sum]
    _ ≤ _ := by
        apply mul_le_mul_of_nonneg_left _ hδ
        exact Real.sum_sqrt_mul_sqrt_le s ha hb

/-- Theorem on gates (a): relative entropy per gate, `log (1+r) - r/(1+r) ≤ r²/2`. -/
theorem entropy_bound (r : ℝ) (hr : 0 ≤ r) : Real.log (1 + r) - r / (1 + r) ≤ r ^ 2 / 2 := by
  have h1 : 0 < 1 + r := by linarith
  -- log(1+r) ≤ r, refined through sqrt: log(1+r) = 2 log √(1+r) ≤ ... ; direct proof by monotonicity
  let f : ℝ → ℝ := fun x => x ^ 2 / 2 + x / (1 + x) - Real.log (1 + x)
  have hd : ∀ x ∈ Set.Ici (0:ℝ), HasDerivAt f (x + 1 / (1 + x) ^ 2 - 1 / (1 + x)) x := by
    intro x hx
    have hx1 : (1 + x) ≠ 0 := by have : (0:ℝ) ≤ x := hx; positivity
    have d1 : HasDerivAt (fun y : ℝ => 1 + y) 1 x := by simpa using (hasDerivAt_id x).const_add 1
    have d2 := ((hasDerivAt_id x).pow 2).div_const 2
    have d3 := (hasDerivAt_id x).div d1 hx1
    have d4 := d1.log hx1
    have d := (d2.add d3).sub d4
    convert d using 1
    simp
  have mono : MonotoneOn f (Set.Ici 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · intro x hx; exact (hd x (interior_subset hx)).differentiableAt.differentiableWithinAt
    · intro x hx
      have hx0 : (0:ℝ) ≤ x := interior_subset hx
      rw [(hd x hx0).deriv]
      have hp : 0 < 1 + x := by linarith
      have : x + 1 / (1 + x) ^ 2 - 1 / (1 + x) = x * ((1 + x) ^ 2 - 1) / (1 + x) ^ 2 := by field_simp; ring
      rw [this]; apply div_nonneg _ (by positivity); apply mul_nonneg hx0; nlinarith
  have := mono (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 hr) hr
  simp only [f] at this; simp at this; linarith

/-- Theorem on gates (b): overlap of the noisy state with the vacuum. -/
theorem overlap (r : ℝ) (hr : 0 ≤ r) : (2 / Real.sqrt ((2 + r) * 2)) ^ 2 = 1 / (1 + r / 2) := by
  have h : 0 ≤ (2 + r) * 2 := by positivity
  rw [div_pow, Real.sq_sqrt h]; field_simp; ring

/-- Theorem on gates (c): the two error probabilities. -/
theorem errors (α β : ℝ) (ha : 0 ≤ α) (hb : 0 ≤ β) :
    Real.sqrt ((1 - α) * β) + Real.sqrt (α * (1 - β)) ≤ Real.sqrt α + Real.sqrt β := by
  have h1 : Real.sqrt ((1 - α) * β) ≤ Real.sqrt β := Real.sqrt_le_sqrt (by nlinarith)
  have h2 : Real.sqrt (α * (1 - β)) ≤ Real.sqrt α := Real.sqrt_le_sqrt (by nlinarith)
  linarith

/-- Interval between the floor and classical gravity. -/
theorem gap (h G m d w c : ℝ) (hh : h ≠ 0) (hG : G ≠ 0) (hm : m ≠ 0) (hd : d ≠ 0) (hc : c ≠ 0) :
    (2 * h * G / (15 * c ^ 5) * m ^ 2 * d ^ 2 * w ^ 5) / (h * (2 * G * m ^ 2 / d ^ 3)) = (w * d / c) ^ 5 / 15 := by
  field_simp
  ring

/-- Price of the direct film: `E²T²⟨h²⟩/4ħ²` with `⟨h²⟩ = 16πħG/5c⁵T²` does not contain `T`. -/
theorem planck (E T h G c : ℝ) (hT : T ≠ 0) (hh : h ≠ 0) (hc : c ≠ 0) :
    E ^ 2 * T ^ 2 * (16 * Real.pi * h * G / (5 * c ^ 5 * T ^ 2)) / (4 * h ^ 2) = 4 * Real.pi / 5 * (E ^ 2 * G / (h * c ^ 5)) := by
  field_simp; ring

/-- Narrow guide: ratio of the roughness factors. -/
theorem roughness (q Δ L : ℝ) (hD : 0 ≤ Δ) (hL : 0 ≤ L) :
    (1 + (q + Δ) ^ 2 * L ^ 2) / (1 + q ^ 2 * L ^ 2) ≤ 1 + Δ * L + Δ ^ 2 * L ^ 2 := by
  have h : 0 < 1 + q ^ 2 * L ^ 2 := by positivity
  rw [div_le_iff₀ h]
  have h1 : 0 ≤ Δ * L := mul_nonneg hD hL
  nlinarith [mul_nonneg h1 (sq_nonneg (q * L - 1)), mul_nonneg (mul_nonneg (sq_nonneg (Δ * L)) (sq_nonneg (q * L))) zero_le_one]

/-- Theorem 100.7, Step 3: the Möbius map sends `w = -a` to `s = 0`, and `(s-a)/η = (1+a)w/(1+aw)`. -/
theorem moebius_zero (a : ℝ) : (-a + a) / (1 + a * (-a)) = 0 := by simp

theorem moebius_step (a w : ℝ) (h1 : 1 + a * w ≠ 0) (h2 : 1 - a ≠ 0) :
    ((w + a) / (1 + a * w) - a) / (1 - a) = (1 + a) * w / (1 + a * w) := by
  field_simp; ring

/-- Theorem 100.7, Step 4: distance of the image from the unit circle. -/
theorem moebius_radius (a r : ℝ) (ha : 0 ≤ a) (ha1 : a < 1) (hr : 0 ≤ r) (hr1 : r < 1) :
    (1 - a) * (1 - r) / 2 ≤ 1 - (r + a) / (1 + a * r) := by
  have h : 0 < 1 + a * r := by positivity
  have e : 1 - (r + a) / (1 + a * r) = (1 - a) * (1 - r) / (1 + a * r) := by field_simp; ring
  rw [e]
  apply div_le_div_of_nonneg_left (mul_nonneg (by linarith) (by linarith)) h
  nlinarith

#print axioms schwarz_pos
#print axioms film_bound
#print axioms entropy_bound
#print axioms planck
end QVAC
