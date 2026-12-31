/-
Free Energy: Magnetic Engine and Power Sources (Jaejun Han)
Machine-checked core of the proofs, fourth part: one free energy for the twenty-five machines.
-/
import Mathlib

open Real Filter Topology

namespace FreeEnergy

/-! ## 17. Common principle (Theorem MV, Lemma MV.0) -/

/-- (MV.4): the load factor of a harmonic is at most `1/(2x)`, `x = nωL`. -/
theorem harmonic_bound (R x : ℝ) (hx : 0 < x) : R / (R ^ 2 + x ^ 2) ≤ 1 / (2 * x) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [sq_nonneg (R - x)]

/-- (MV.4): it is reached at `R = x`. -/
theorem harmonic_bound_reached (x : ℝ) (hx : 0 < x) : x / (x ^ 2 + x ^ 2) = 1 / (2 * x) := by
  field_simp
  ring

/-- (MV.2): the free energy and the energy of motion together change by the losses only.
    `P` is the power of the vacuum, `Fq` the conservative and `D` the damping force. -/
theorem machine_balance (T F : ℝ → ℝ) (P Fq v D i R t : ℝ)
    (hT : HasDerivAt T (P - Fq * v - D * v * v) t)
    (hF : HasDerivAt F (-P + Fq * v + i * (-(R * i))) t) :
    HasDerivAt (fun s => T s + F s) (-(D * v ^ 2) - R * i ^ 2) t := by
  convert hT.add hF using 1
  ring

/-- (MV.5): sum of the gap series, `g₀ = a(1+r²)/(2r)`, `S = a(1-r²)/(2r)`. -/
theorem gap_series_sum (a r c : ℝ) (ha : 0 < a) (hr0 : 0 < r) (hr1 : r < 1) (hc : |c| ≤ 1) :
    1 / (a * (1 + r ^ 2) / (2 * r) - a * c) =
      1 / (a * (1 - r ^ 2) / (2 * r)) * ((1 - r ^ 2) / (1 - 2 * r * c + r ^ 2)) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hc
  have hr2 : 0 < 1 - r ^ 2 := by nlinarith
  have hd : 0 < 1 - 2 * r * c + r ^ 2 := by nlinarith [mul_nonneg hr0.le (sub_nonneg.mpr h2), sq_nonneg (1 - r), mul_pos (sub_pos.mpr hr1) (sub_pos.mpr hr1)]
  have e : a * (1 + r ^ 2) / (2 * r) - a * c = a * (1 - 2 * r * c + r ^ 2) / (2 * r) := by
    field_simp
    ring
  rw [e]
  field_simp

/-! ## 18. Single machines -/

/-- M02 (MV.7): a gate in step with the poles raises the pole harmonic. -/
theorem cam_gain (k g0 S r : ℝ) (hk : 0 < k) (hS : 0 < S) (hg : S < g0) (hr : 0 < r) :
    k / g0 < k / S * (1 + r) := by
  have h1 : k / g0 < k / S := div_lt_div_of_pos_left hk hS hg
  have h2 : 0 < k / S := by positivity
  nlinarith

/-- M04 (MV.9), M01: curvature of rocker and gap pull at the middle. -/
theorem rocker_opening (kt c l g0 : ℝ) (hg : 0 < g0) :
    kt - 2 * c * l ^ 2 / g0 ^ 3 < 0 ↔ kt * g0 ^ 3 < 2 * c * l ^ 2 := by
  rw [sub_neg, lt_div_iff₀ (by positivity)]

/-- M08, M18, M20 (MV.13), (MV.25): the greatest force does not depend on the resistance. -/
theorem drag_bound (R x : ℝ) : R * x / (R ^ 2 + x ^ 2) ≤ 1 / 2 := by
  by_cases h : R ^ 2 + x ^ 2 = 0
  · rw [h, div_zero]; norm_num
  · have hp : 0 < R ^ 2 + x ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm h)
    rw [div_le_div_iff₀ hp (by norm_num)]
    nlinarith [sq_nonneg (R - x)]

/-- M11: the potential of the latch is the normal form of the opened branch. -/
theorem latch_normal_form (a b x : ℝ) :
    a / 4 * (x ^ 2 - b ^ 2) ^ 2 - a / 4 * b ^ 4 = -(a * b ^ 2) / 2 * x ^ 2 + a / 4 * x ^ 4 := by ring

/-- M11: its barrier is the depth `λ₋²/(4g₄)`. -/
theorem latch_barrier (a b : ℝ) (ha : a ≠ 0) : (-(a * b ^ 2)) ^ 2 / (4 * a) = a * b ^ 4 / 4 := by
  field_simp

/-- M11 (MV.16): greatest restoring force of the left valley, in the form `u(1-u²) ≤ 2/(3√3)`. -/
theorem latch_spinodal_force (u : ℝ) (h0 : 0 ≤ u) :
    u * (1 - u ^ 2) ≤ 2 / (3 * sqrt 3) := by
  have h3 : sqrt 3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have hp : 0 < sqrt 3 := sqrt_pos.mpr (by norm_num)
  rw [le_div_iff₀ (by positivity)]
  have key : 0 ≤ (sqrt 3 * u - 1) ^ 2 * (sqrt 3 * u + 2) := by positivity
  have e : (sqrt 3 * u - 1) ^ 2 * (sqrt 3 * u + 2) = sqrt 3 ^ 2 * sqrt 3 * u ^ 3 - 3 * sqrt 3 * u + 2 := by ring
  rw [e, h3] at key
  nlinarith

/-- M14 (MV.19): greatest work in terms of the coupling. -/
theorem coupling_work (Ks Gs L s : ℝ) (hK : 0 < Ks) (hL : 0 < L) :
    π * (1 - Ks / (Ks + Gs ^ 2 / L)) * (1 / 2 * (Ks + Gs ^ 2 / L) * s ^ 2)
      = π / (2 * L) * (Gs * s) ^ 2 := by
  have : 0 < Ks + Gs ^ 2 / L := by positivity
  field_simp
  ring

/-- M17 (MV.22): cells needed when the energy passes through heat. -/
theorem heat_cells (W Qh K ET eta : ℝ) (he : 0 < eta) (hE : 0 < ET) (h1 : W ≤ Qh * eta)
    (h2 : Qh ≤ K * ET) : W / (eta * ET) ≤ K := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith

/-- M18 (MV.23): share of the jet power. -/
theorem turbine_share (y : ℝ) : 4 * y * (1 - y) ≤ 1 := by nlinarith [sq_nonneg (1 - 2 * y)]

/-- M18: the best speed is half the speed of the jet. -/
theorem turbine_best (y : ℝ) : 4 * y * (1 - y) = 1 ↔ y = 1 / 2 := by
  constructor
  · intro h
    have : (1 - 2 * y) ^ 2 = 0 := by linarith [show (1 - 2 * y) ^ 2 = 1 - 4 * y * (1 - y) by ring]
    have := pow_eq_zero_iff (two_ne_zero) |>.mp this
    linarith
  · rintro rfl; norm_num

/-- M23 (MV.28): the ring has a free wave only from the second order on. -/
theorem ring_wave_order (n : ℕ) (hn : 1 ≤ n) :
    (n : ℝ) ^ 2 * ((n : ℝ) ^ 2 - 1) ^ 2 / ((n : ℝ) ^ 2 + 1) = 0 ↔ n = 1 := by
  have h0 : (1 : ℝ) ≤ n := by exact_mod_cast hn
  constructor
  · intro h
    rw [div_eq_zero_iff] at h
    rcases h with h | h
    · rcases mul_eq_zero.mp h with h | h
      · nlinarith
      · have h1 : (n : ℝ) ^ 2 - 1 = 0 := pow_eq_zero_iff (two_ne_zero) |>.mp h
        have h2 : (n : ℝ) = 1 := by nlinarith
        exact_mod_cast h2
    · nlinarith
  · rintro rfl; norm_num

/-- M25 (MV.31): the magnetoelectric coupling stays below the bound of positivity. -/
theorem magnetoelectric_bound (d g K L C : ℝ) (hK : 0 < K) (hL : 0 < L) (hC : 0 < C) :
    (d * g / K) ^ 2 < (L + g ^ 2 / K) * (C + d ^ 2 / K) := by
  have h : (L + g ^ 2 / K) * (C + d ^ 2 / K) - (d * g / K) ^ 2 = L * C + L * (d ^ 2 / K) + g ^ 2 / K * C := by
    field_simp
    ring
  have : 0 < L * C + L * (d ^ 2 / K) + g ^ 2 / K * C := by positivity
  linarith

end FreeEnergy
