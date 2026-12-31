import Mathlib
open Real
namespace FreeEnergy

/-- J.117 (b): the level energy stays below its quadratic expansion. -/
theorem level_quadratic (E D : ℝ) (hE : 0 < E) : √(E ^ 2 + D ^ 2) ≤ E + D ^ 2 / (2 * E) := by
  apply Real.sqrt_le_iff.mpr
  constructor
  · positivity
  · have : (E + D ^ 2 / (2 * E)) ^ 2 = E ^ 2 + D ^ 2 + (D ^ 2 / (2 * E)) ^ 2 := by
      field_simp; ring
    rw [this]; nlinarith [sq_nonneg (D ^ 2 / (2 * E))]

/-- J.117 (a): the quartic sum is positive for every nonempty set of levels. -/
theorem quartic_sum_pos {ι : Type*} (s : Finset ι) (hs : s.Nonempty) (E : ι → ℝ)
    (hE : ∀ i ∈ s, 0 < E i) (V : ℝ) (hV : 0 < V) : 0 < 1 / (4 * V) * ∑ i ∈ s, 1 / E i ^ 3 := by
  have h : 0 < ∑ i ∈ s, 1 / E i ^ 3 :=
    Finset.sum_pos (fun i hi => by have := hE i hi; positivity) hs
  positivity

/-- J.116, Step 2: the Schwarz bound for a product kernel. -/
theorem schwarz_kernel {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (A B : ℝ) (hA : 0 ≤ A)
    (ha : ∑ i ∈ s, a i ^ 2 ≤ A ^ 2) (hb : ∑ i ∈ s, b i ^ 2 ≤ B ^ 2) (hB : 0 ≤ B) :
    |∑ i ∈ s, a i * b i| ≤ A * B := by
  apply abs_le_of_sq_le_sq _ (mul_nonneg hA hB)
  have h := Finset.sum_mul_sq_le_sq_mul_sq s a b
  have h2 : (∑ i ∈ s, a i ^ 2) * ∑ i ∈ s, b i ^ 2 ≤ A ^ 2 * B ^ 2 :=
    mul_le_mul ha hb (Finset.sum_nonneg fun i _ => sq_nonneg _) (sq_nonneg A)
  nlinarith

/-- J.116, Step 4: a covariance is at most twice the product of the bounds. -/
theorem covariance_bound (cl c l C D : ℝ) (h1 : |cl| ≤ C * D) (h2 : |c| ≤ C) (h3 : |l| ≤ D)
    (hC : 0 ≤ C) : |cl - c * l| ≤ 2 * (C * D) := by
  have h : |c * l| ≤ C * D := by
    rw [abs_mul]; exact mul_le_mul h2 h3 (abs_nonneg l) hC
  calc |cl - c * l| ≤ |cl| + |c * l| := abs_sub _ _
    _ ≤ 2 * (C * D) := by linarith

/-- J.118 (a): the current law makes the difference of two states fall. -/
theorem circuit_contracts (dl di Lp : ℝ) (h : dl ^ 2 / Lp ≤ di * dl) (hL : 0 < Lp) (hd : dl ≠ 0) :
    -(dl * di) < 0 := by
  have : 0 < dl ^ 2 / Lp := by positivity
  linarith [mul_comm di dl]

/-- J.118 (c): the load receives what the losses leave. -/
theorem iron_balance (src P c d fe : ℝ) (h : src = P + c + d + fe) : src - c - d - fe = P := by
  linarith

/-- J.119 (b): the greatest load power behind a resistance. -/
theorem boundary_load (e r x : ℝ) (hr : 0 < r) (hx : 0 < x) :
    e ^ 2 * x / (2 * (r + x) ^ 2) ≤ e ^ 2 / (8 * r) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sq_nonneg e) (sq_nonneg (r - x))]

/-- J.119 (c): the jump condition of the shell gives the share that passes. -/
theorem shell_share (Hin H0 k : ℂ) (h : 3 / 2 * (Hin - H0) = -(k * Hin)) (hk : 1 + 2 / 3 * k ≠ 0) :
    Hin = H0 / (1 + 2 / 3 * k) := by
  rw [eq_div_iff hk]; linear_combination 2 / 3 * h

/-- J.120 (c): the net force at the start. -/
theorem start_force : (1.495 : ℝ) - 0.15 = 1.345 ∧ (0 : ℝ) < 1.495 - 0.15 := by norm_num

/-- J.121 (a): energy per volume of the container. -/
theorem container_density (mu B V phi : ℝ) (hV : V ≠ 0) :
    mu * (B * V / phi) / V = mu * B / phi := by
  field_simp

/-- J.121 (c): the running time of a container. -/
theorem container_time (mu B V phi P : ℝ) (hP : P ≠ 0) :
    P * (mu * B * V / (phi * P)) = mu * B * V / phi := by
  field_simp

/-- J.121 (d): no upper bound in the number of containers. -/
theorem containers_unbounded (t T : ℝ) (ht : 0 < t) : ∃ n : ℕ, T < n * t := by
  obtain ⟨n, hn⟩ := exists_nat_gt (T / t)
  exact ⟨n, by rwa [div_lt_iff₀ ht] at hn⟩

/-- J.122 (a): the spectral condition bounds the work of one device. -/
theorem spectral_work (M c W : ℝ) (h : 0 ≤ M * c ^ 2 - W) : W ≤ M * c ^ 2 := by linarith

/-- J.122 (a): the harmonic range of the mode. -/
theorem harmonic_range (low kin rel Mc : ℝ) (h1 : low - kin ≤ rel) (h2 : rel ≤ Mc) :
    low ≤ Mc + kin := by linarith

/-- J.123 (a): a constant in the energy density drops out of every difference. -/
theorem constant_drops (a b C V : ℝ) : (a + C * V) - (b + C * V) = a - b := by ring

/-- J.124 (a), (b): onset of the opening and the strength g0. -/
theorem onset_strength (g dB Z C dw : ℝ) (hg : 0 ≤ g) (hB : 0 < dB) (hZ : 0 ≤ Z * C) (hw : 0 ≤ dw) :
    g ^ 2 * dB ^ 2 / 4 ≤ Z * C * dw ^ 2 ↔ g ≤ 2 * √(Z * C) * dw / dB := by
  rw [le_div_iff₀ hB]
  have hs := Real.sq_sqrt hZ
  have h0 := Real.sqrt_nonneg (Z * C)
  constructor
  · intro h
    apply (sq_le_sq₀ (by positivity) (by positivity)).mp
    calc (g * dB) ^ 2 = 4 * (g ^ 2 * dB ^ 2 / 4) := by ring
      _ ≤ 4 * (Z * C * dw ^ 2) := by linarith
      _ = (2 * √(Z * C) * dw) ^ 2 := by rw [mul_pow, mul_pow, hs]; ring
  · intro h
    have h1 : (g * dB) ^ 2 ≤ (2 * √(Z * C) * dw) ^ 2 := pow_le_pow_left₀ (by positivity) h 2
    have h2 : (2 * √(Z * C) * dw) ^ 2 = 4 * (Z * C * dw ^ 2) := by rw [mul_pow, mul_pow, hs]; ring
    nlinarith

end FreeEnergy
