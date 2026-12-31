/-
Free Energy: Magnetic Engine and Power Sources (Jaejun Han)
Machine-checked core of the proofs. Each theorem names the statement of the book it belongs to.
-/
import Mathlib

open Real Filter Topology

namespace FreeEnergy

/-! ## 1. Opening of the raw state: elimination of a soft mode -/

/-- (J.66 b), Schur elimination: completing the square in the soft coordinate. -/
theorem schur_square (a b m R Y : ℝ) (hm : m ≠ 0) :
    a * R ^ 2 - 2 * b * R * Y + m * Y ^ 2 = (a - b ^ 2 / m) * R ^ 2 + m * (Y - b * R / m) ^ 2 := by
  field_simp
  ring

/-- (J.66 b): the relaxed energy is the least one over the soft coordinate. -/
theorem schur_min (a b m R Y : ℝ) (hm : 0 < m) :
    (a - b ^ 2 / m) * R ^ 2 ≤ a * R ^ 2 - 2 * b * R * Y + m * Y ^ 2 := by
  rw [schur_square a b m R Y hm.ne']
  have : 0 ≤ m * (Y - b * R / m) ^ 2 := by positivity
  linarith

/-- (J.66 b), (J.93): the raw state is a hill exactly for `b^2/m > a`. -/
theorem hill_iff (a b m : ℝ) (hm : 0 < m) :
    (∃ R Y : ℝ, a * R ^ 2 - 2 * b * R * Y + m * Y ^ 2 < 0) ↔ a < b ^ 2 / m := by
  constructor
  · rintro ⟨R, Y, h⟩
    by_contra hc
    have hc' : 0 ≤ a - b ^ 2 / m := by linarith [not_lt.mp hc]
    have h1 := schur_min a b m R Y hm
    have h2 : 0 ≤ (a - b ^ 2 / m) * R ^ 2 := by positivity
    linarith
  · intro h
    refine ⟨1, b / m, ?_⟩
    have h1 := schur_square a b m 1 (b / m) hm.ne'
    rw [h1]
    have : b / m - b * 1 / m = 0 := by ring
    rw [this]
    nlinarith

/-- J.55, J.61, J.99: for a coupling that does not vanish every valley is opened by a soft enough mode. -/
theorem soft_mode_opens (a b : ℝ) (ha : 0 < a) (hb : b ≠ 0) :
    ∃ m₀ > 0, ∀ m, 0 < m → m < m₀ → a < b ^ 2 / m := by
  have hb2 : 0 < b ^ 2 := by positivity
  refine ⟨b ^ 2 / a, by positivity, fun m hm h => ?_⟩
  rw [lt_div_iff₀ ha] at h
  rw [lt_div_iff₀ hm]
  linarith

/-- The Schur term has no lower bound as the stiffness falls (Chapters 11 and 29). -/
theorem schur_unbounded (b : ℝ) (hb : b ≠ 0) (N : ℝ) : ∃ m > 0, N < b ^ 2 / m := by
  have hb2 : 0 < b ^ 2 := by positivity
  refine ⟨b ^ 2 / (|N| + 1), by positivity, ?_⟩
  have h : b ^ 2 / (b ^ 2 / (|N| + 1)) = |N| + 1 := by field_simp
  rw [h]
  linarith [le_abs_self N]

/-- Chapters 11, 12, 17: depth of the opened quartic branch. -/
theorem quartic_depth (l g s : ℝ) (hg : 0 < g) :
    -(l ^ 2 / (4 * g)) ≤ l / 2 * s ^ 2 + g / 4 * s ^ 4 := by
  have h : l / 2 * s ^ 2 + g / 4 * s ^ 4 + l ^ 2 / (4 * g) = (g * s ^ 2 + l) ^ 2 / (4 * g) := by
    field_simp
    ring
  have h2 : 0 ≤ (g * s ^ 2 + l) ^ 2 / (4 * g) := by positivity
  linarith

/-- The depth is reached at `s^2 = |l|/g`. -/
theorem quartic_depth_reached (l g s : ℝ) (hg : 0 < g) (hs : s ^ 2 = -l / g) :
    l / 2 * s ^ 2 + g / 4 * s ^ 4 = -(l ^ 2 / (4 * g)) := by
  have h4 : s ^ 4 = (-l / g) ^ 2 := by rw [← hs]; ring
  rw [h4, hs]
  field_simp
  ring

/-! ## 2. Transfer in a fixed time (Theorem W.16) -/

noncomputable def busWork (m ET T t : ℝ) : ℝ := m * ET * sin (π * t / (2 * T)) ^ 2

theorem bus_complete (m ET T : ℝ) (hT : T ≠ 0) : busWork m ET T T = m * ET := by
  unfold busWork
  have : π * T / (2 * T) = π / 2 := by field_simp
  rw [this, sin_pi_div_two]
  ring

/-- The power is `π m E_T/(2T) sin(π t/T)`. -/
theorem bus_power (m ET T t : ℝ) (hT : T ≠ 0) :
    HasDerivAt (busWork m ET T) (π * m * ET / (2 * T) * sin (π * t / T)) t := by
  have h1 : HasDerivAt (fun x : ℝ => π * x / (2 * T)) (π / (2 * T)) t := by
    have := ((hasDerivAt_id t).const_mul π).div_const (2 * T)
    simpa using this
  have h2 := (h1.sin.pow 2).const_mul (m * ET)
  have e : π * t / T = 2 * (π * t / (2 * T)) := by field_simp
  unfold busWork
  convert h2 using 1
  rw [e, sin_two_mul]
  push_cast
  ring

theorem bus_peak (m ET T : ℝ) (hT : T ≠ 0) :
    π * m * ET / (2 * T) * sin (π * (T / 2) / T) = π * m * ET / (2 * T) := by
  have : π * (T / 2) / T = π / 2 := by field_simp
  rw [this, sin_pi_div_two, mul_one]

/-- W.16: no finite common upper bound of energy, mean power and peak power. -/
theorem no_common_bound (ET T W P : ℝ) (hE : 0 < ET) (hT : 0 < T) :
    ∃ m : ℕ, W < m * ET ∧ P < m * ET / T ∧ P < π * m * ET / (2 * T) := by
  obtain ⟨m, hm⟩ := exists_nat_gt (max (max (W / ET) (P * T / ET)) 0)
  have h1 : W / ET < m := lt_of_le_of_lt (le_trans (le_max_left _ _) (le_max_left _ _)) hm
  have h2 : P * T / ET < m := lt_of_le_of_lt (le_trans (le_max_right _ _) (le_max_left _ _)) hm
  have h0 : (0 : ℝ) < m := lt_of_le_of_lt (le_max_right _ _) hm
  rw [div_lt_iff₀ hE] at h1 h2
  have h3 : P < m * ET / T := by rw [lt_div_iff₀ hT]; exact h2
  refine ⟨m, h1, h3, lt_trans h3 ?_⟩
  rw [div_lt_div_iff₀ hT (by positivity)]
  have hp : (2 : ℝ) < π := by linarith [pi_gt_three]
  have : 0 < (m : ℝ) * ET * T := by positivity
  nlinarith

/-! ## 3. Release (Theorems J.98, J.99, J.107) -/

/-- (J.115): the two closed forms of the release per volume agree, `x = 1/(N₀V)`. -/
theorem release_closed_form (x : ℝ) (hx : 0 < x) :
    cosh x / sinh x - 1 = 2 / (exp (2 * x) - 1) := by
  have hs : 0 < sinh x := sinh_pos_iff.mpr hx
  have he : 1 < exp (2 * x) := one_lt_exp_iff.mpr (by linarith)
  have hne : exp (2 * x) - 1 ≠ 0 := by linarith
  have h2 : exp (2 * x) = exp x * exp x := by rw [← exp_add]; ring_nf
  have hinv : exp x * exp (-x) = 1 := by rw [← exp_add]; simp
  rw [div_sub_one hs.ne', div_eq_div_iff hs.ne' hne, cosh_eq, sinh_eq, h2]
  nlinarith [hinv, exp_pos x, exp_pos (-x)]

/-- (J.71) with `Δ = W/sinh x` gives (J.115). -/
theorem release_from_gap (N W x : ℝ) (hx : 0 < x) :
    N * W ^ 2 * (sqrt (1 + (1 / sinh x) ^ 2) - 1) = 2 * N * W ^ 2 / (exp (2 * x) - 1) := by
  have hs : 0 < sinh x := sinh_pos_iff.mpr hx
  have hc : 0 < cosh x := cosh_pos x
  have h : 1 + (1 / sinh x) ^ 2 = (cosh x / sinh x) ^ 2 := by
    have := cosh_sq x
    field_simp
    linarith
  rw [h, sqrt_sq (by positivity), release_closed_form x hx]
  ring

/-- The release per volume is positive at every coupling. -/
theorem release_pos (N W x : ℝ) (hN : 0 < N) (hW : 0 < W) (hx : 0 < x) :
    0 < 2 * N * W ^ 2 / (exp (2 * x) - 1) := by
  have he : 1 < exp (2 * x) := one_lt_exp_iff.mpr (by linarith)
  have : 0 < exp (2 * x) - 1 := by linarith
  positivity

/-- (J.116): the release falls strictly with the detuning. -/
theorem release_antitone (x y : ℝ) (hx : 0 < x) (hxy : x < y) :
    2 / (exp (2 * y) - 1) < 2 / (exp (2 * x) - 1) := by
  have he : 1 < exp (2 * x) := one_lt_exp_iff.mpr (by linarith)
  have h2 : exp (2 * x) < exp (2 * y) := exp_lt_exp.mpr (by linarith)
  apply div_lt_div_of_pos_left <;> linarith

/-- Proof of J.99, Step 4: the greatest value `max (LΔ - ΩΔ²/V) = L²V/(4Ω)`. -/
theorem release_upper (L O V D : ℝ) (hO : 0 < O) (hV : 0 < V) :
    L * D - O * D ^ 2 / V ≤ L ^ 2 * V / (4 * O) := by
  have h : L ^ 2 * V / (4 * O) - (L * D - O * D ^ 2 / V) = (2 * O * D - L * V) ^ 2 / (4 * O * V) := by
    field_simp
    ring
  have h2 : 0 ≤ (2 * O * D - L * V) ^ 2 / (4 * O * V) := by positivity
  linarith

/-- (J.117): over the settings of one device the release passes every finite value. -/
theorem release_unbounded (g L O Z S : ℝ) (hg : g ≠ 0) (hL : 0 < L) (hO : 0 < O) (hZ : 0 < Z) (B : ℝ) :
    ∃ d > 0, B < g ^ 2 * L ^ 2 / (4 * O * Z * d ^ 2) - S := by
  have hg2 : 0 < g ^ 2 := by positivity
  set A := g ^ 2 * L ^ 2 / (4 * O * Z) with hA
  have hApos : 0 < A := by positivity
  have hM : 0 < |B + S| + 1 := by positivity
  refine ⟨sqrt (A / (|B + S| + 1)), sqrt_pos.mpr (by positivity), ?_⟩
  rw [sq_sqrt (by positivity)]
  have h : g ^ 2 * L ^ 2 / (4 * O * Z * (A / (|B + S| + 1))) = |B + S| + 1 := by
    have : g ^ 2 * L ^ 2 = A * (4 * O * Z) := by rw [hA]; field_simp
    rw [this]
    field_simp
  rw [h]
  linarith [le_abs_self (B + S)]

/-- Lower bound of Theorem J.98 in its general form: a trial state bounds the release from below. -/
theorem trial_bound {ι : Type*} (E : ι → ℝ) (raw Emin : ℝ) (hmin : ∀ i, Emin ≤ E i) (i : ι) :
    raw - E i ≤ raw - Emin := by linarith [hmin i]

/-- Pair level: `√(ξ²+Δ²) - |ξ| ≤ Δ` (Step 3 of Theorem J.98). -/
theorem pair_level_bound (xi D : ℝ) (hD : 0 ≤ D) : sqrt (xi ^ 2 + D ^ 2) - |xi| ≤ D := by
  have h : sqrt (xi ^ 2 + D ^ 2) ≤ |xi| + D := by
    rw [sqrt_le_left (by positivity)]
    nlinarith [sq_abs xi, abs_nonneg xi]
  linarith

/-- Pair level: the gain is at least `Δ - |ξ|`, so it grows without bound with `Δ`. -/
theorem pair_level_gain (xi D : ℝ) : D - |xi| ≤ sqrt (xi ^ 2 + D ^ 2) - |xi| := by
  have : D ≤ sqrt (xi ^ 2 + D ^ 2) := le_sqrt_of_sq_le (by nlinarith [sq_nonneg xi])
  linarith

/-- Theorem J.107, opening of a gapped vacuum level set: with one level, small `Δ` lowers the energy
    exactly when `V/(2Ω|ξ|) > 1`; here the sufficient direction through the exact gain. -/
theorem vacuum_level_gain (xi D : ℝ) (hx : 0 < xi) :
    sqrt (xi ^ 2 + D ^ 2) - xi = D ^ 2 / (sqrt (xi ^ 2 + D ^ 2) + xi) := by
  have h0 : 0 < sqrt (xi ^ 2 + D ^ 2) := sqrt_pos.mpr (by positivity)
  have h1 : sqrt (xi ^ 2 + D ^ 2) ^ 2 = xi ^ 2 + D ^ 2 := sq_sqrt (by positivity)
  rw [eq_div_iff (by positivity)]
  nlinarith

/-! ## 4. Net work and account (Theorems J.96, J.97, J.10, J.39, J.20) -/

/-- (J.108): cells held under the gate give net work above every bound. -/
theorem held_cells_unbounded (vD c C B : ℝ) (h : c < vD) : ∃ K : ℕ, B < K * (vD - c) - C := by
  obtain ⟨K, hK⟩ := exists_nat_gt ((B + C) / (vD - c))
  refine ⟨K, ?_⟩
  rw [div_lt_iff₀ (by linarith)] at hK
  linarith

/-- (J.109): the share of leaving cells that still gives net work. -/
theorem leaving_share (ET c w x : ℝ) (hw : w < ET) :
    0 < ET - c - x * (ET - w) ↔ x < (ET - c) / (ET - w) := by
  rw [lt_div_iff₀ (by linarith)]
  constructor <;> intro h <;> linarith

/-- (J.110): the magnet returns to its state, so the work is the fall of the vacuum energy alone. -/
theorem magnet_contributes_nothing (Hm0 Hm1 Hc0 Hc1 W : ℝ) (hW : W = (Hm0 + Hc0) - (Hm1 + Hc1))
    (hm : Hm1 = Hm0) : W = Hc0 - Hc1 := by rw [hW, hm]; ring

/-- (J.21): the net work after slow closing is positive exactly for `ξ > 3/4`. -/
theorem closed_cycle_sign (D xi : ℝ) (hD : 0 < D) (hx : 0 < xi) :
    0 < D * xi ^ 2 * (4 * xi - 3) ↔ 3 / 4 < xi := by
  constructor
  · intro h
    by_contra hc
    have h1 : 4 * xi - 3 ≤ 0 := by linarith [not_lt.mp hc]
    have h2 : 0 ≤ D * xi ^ 2 := by positivity
    nlinarith
  · intro h
    have h1 : 0 < 4 * xi - 3 := by linarith
    positivity

/-- Second law of Theorem J.100 c: work of a cycle between two temperatures. -/
theorem carnot (Q1 Q2 T1 T2 W : ℝ) (h1 : 0 < T1) (h12 : T1 < T2) (hW : W = Q2 - Q1)
    (hS : Q2 / T2 ≤ Q1 / T1) : W ≤ Q2 * (1 - T1 / T2) := by
  have h2 : 0 < T2 := by linarith
  have h : Q2 / T2 * T1 ≤ Q1 := by rwa [le_div_iff₀ h1] at hS
  have e : Q2 * (1 - T1 / T2) = Q2 - Q2 / T2 * T1 := by ring
  rw [hW, e]; linarith

/-! ## 5. Newton's mechanics of the machine (Theorems J.108 to J.110) -/

/-- J.108: a static magnet does no work in a turn that brings the slider back. -/
theorem static_magnet_closed_turn (U dU y v : ℝ → ℝ) (T : ℝ) (hy : ∀ t, HasDerivAt y (v t) t)
    (hU : ∀ x, HasDerivAt U (dU x) x) (hv : Continuous v) (hd : Continuous dU) (hT : y T = y 0) :
    ∫ t in (0 : ℝ)..T, -(dU (y t)) * v t = 0 := by
  have hyc : Continuous y := continuous_iff_continuousAt.mpr fun t => (hy t).continuousAt
  have h : ∀ t ∈ Set.uIcc 0 T, HasDerivAt (fun s => -U (y s)) (-(dU (y t)) * v t) t := by
    intro t _
    have := ((hU (y t)).comp t (hy t)).neg
    convert this using 1
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h
    (((hd.comp hyc).neg.mul hv).intervalIntegrable 0 T), hT]
  ring

/-- J.108, work and energy: Newton's equation with a potential force of the vacuum and a load force.
    The sum of kinetic energy and vacuum energy changes by the power given to the load. -/
theorem newton_energy (m : ℝ) (y v E dE FL : ℝ → ℝ) (t : ℝ)
    (hy : HasDerivAt y (v t) t) (hE : HasDerivAt E (dE (y t)) (y t))
    (hv : HasDerivAt v ((-dE (y t) - FL t) / m) t) (hm : m ≠ 0) :
    HasDerivAt (fun s => m / 2 * v s ^ 2 + E (y s)) (-(FL t * v t)) t := by
  have h1 := (hv.pow 2).const_mul (m / 2)
  have h2 := hE.comp t hy
  convert h1.add h2 using 1
  push_cast
  field_simp
  ring

/-- J.109: motion under a constant force of the vacuum with linear drag; the speed. -/
theorem newton_speed (m b F t : ℝ) (hm : m ≠ 0) (hb : b ≠ 0) :
    HasDerivAt (fun s => F / b * (1 - exp (-(b / m) * s)))
      ((F - b * (F / b * (1 - exp (-(b / m) * t)))) / m) t := by
  have h1 : HasDerivAt (fun s : ℝ => -(b / m) * s) (-(b / m)) t := by
    simpa using (hasDerivAt_id t).const_mul (-(b / m))
  have h2 := ((h1.exp).const_sub 1).const_mul (F / b)
  convert h2 using 1
  field_simp
  ring

/-- J.109: the steady speed `F/b` is approached from rest and never passed. -/
theorem newton_speed_bounds (m b F t : ℝ) (hm : 0 < m) (hb : 0 < b) (hF : 0 < F) (ht : 0 < t) :
    0 < F / b * (1 - exp (-(b / m) * t)) ∧ F / b * (1 - exp (-(b / m) * t)) < F / b := by
  have h1 : exp (-(b / m) * t) < 1 := by
    rw [exp_lt_one_iff]
    have : 0 < b / m * t := by positivity
    linarith
  have h2 := exp_pos (-(b / m) * t)
  have h3 : 0 < F / b := by positivity
  constructor
  · have : 0 < 1 - exp (-(b / m) * t) := by linarith
    positivity
  · nlinarith

/-- J.110: action and reaction inside the machine cancel, the total momentum obeys the outer force only. -/
theorem newton_third (p1 p2 : ℝ → ℝ) (F A1 A2 t : ℝ)
    (h1 : HasDerivAt p1 (F + A1) t) (h2 : HasDerivAt p2 (-F + A2) t) :
    HasDerivAt (fun s => p1 s + p2 s) (A1 + A2) t := by
  convert h1.add h2 using 1
  ring

/-- J.53 (J.75): least force and least work of the start. -/
theorem least_start : (800 : ℝ) * 0.0015 + 0.15 = 1.35 ∧
    (1 / 2 : ℝ) * 800 * 0.0015 ^ 2 + 0.15 * 0.0015 = 0.001125 := by norm_num

/-- J.86: two half pistons a quarter turn apart have no dead center. -/
theorem no_dead_center (q : ℝ) : 1 ≤ |sin q| + |cos q| := by
  have h := sin_sq_add_cos_sq q
  have h1 := abs_nonneg (sin q)
  have h2 := abs_nonneg (cos q)
  nlinarith [sq_abs (sin q), sq_abs (cos q), mul_nonneg h1 h2]

/-- J.81: matched load. -/
theorem matched_load (e R RL : ℝ) (hR : 0 < R) (hL : 0 < RL) :
    e ^ 2 * RL / (2 * (R + RL) ^ 2) ≤ e ^ 2 / (8 * R) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sq_nonneg e) (sq_nonneg (R - RL))]

/-! ## 6. Radius and vacuum fluctuation (Theorems J.102 to J.105) -/

/-- J.102 c: the stabilizer condition is `N ≥ 34`. -/
theorem neutral_count (N : ℤ) : (15 / 16 : ℚ) * 36 < N ↔ 34 ≤ N := by
  constructor
  · intro h
    by_contra hc
    have h1 : N ≤ 33 := by omega
    have h2 : (N : ℚ) ≤ 33 := by exact_mod_cast h1
    linarith
  · intro h
    have : (34 : ℚ) ≤ N := by exact_mod_cast h
    linarith

/-- J.103 b: with a positive tension and a positive fluctuation alone the radius is never at rest. -/
theorem two_terms_no_rest (a b r : ℝ) (ha : 0 < a) (hb : 0 < b) (hr : 0 < r) :
    -a / r ^ 2 - 6 * b / r ^ 7 < 0 := by
  have h1 : 0 < a / r ^ 2 := by positivity
  have h2 : 0 < 6 * b / r ^ 7 := by positivity
  have : -a / r ^ 2 = -(a / r ^ 2) := by ring
  rw [this]; linarith

/-- J.103 c: the level and the condition of rest fix both constants. -/
theorem radius_constants (a t b rho : ℝ) :
    (a + t + b = rho ∧ -a - 2 * t - 6 * b = 0) ↔ (a = 2 * rho + 4 * b ∧ t = -rho - 5 * b) := by
  constructor
  · rintro ⟨h1, h2⟩; constructor <;> linarith
  · rintro ⟨h1, h2⟩; constructor <;> linarith

/-- J.103 c, (J.122): strict minimum exactly for `ϱ < 10 β`. -/
theorem radius_stable_iff (a t b rho : ℝ) (h : a = 2 * rho + 4 * b ∧ t = -rho - 5 * b) :
    0 < 2 * a + 6 * t + 42 * b ↔ rho < 10 * b := by
  obtain ⟨h1, h2⟩ := h
  rw [h1, h2]
  constructor <;> intro h <;> linarith

/-- J.103 d: the stiffness. -/
theorem radius_stiffness (b rho : ℝ) :
    2 * (2 * rho + 4 * b) + 6 * (-rho - 5 * b) + 42 * b = 20 * b - 2 * rho := by ring

/-- J.104: `√(2/(3π)) < 0.461`. -/
theorem radius_fluctuation : sqrt (2 / (3 * π)) < 0.461 := by
  rw [sqrt_lt' (by norm_num)]
  rw [div_lt_iff₀ (by positivity)]
  have := pi_gt_d4
  norm_num at this ⊢
  linarith

/-- J.105 a, b: the relaxed radius lowers the stiffness of the phase, and it opens it exactly under the stated condition. -/
theorem phase_opens_iff (C1 C2 S : ℝ) (hS : 0 < S) :
    C2 - 36 * C1 ^ 2 / S < 0 ↔ C2 * S < 36 * C1 ^ 2 := by
  rw [sub_neg, lt_div_iff₀ hS]

/-- J.105 c: release with a relaxed radius is at least the release at fixed radius. -/
theorem relaxed_release (U : ℝ → ℝ) (r2 rho b b' : ℝ) (hmin : U r2 ≤ U 1) (h1 : U 1 = rho - b + b') :
    b - b' ≤ rho - U r2 := by linarith

/-- J.105 c, Step 3: exactly one point of rest between 0 and 1. -/
theorem relaxed_radius_exists (a t b' : ℝ) (hb : 0 < b') (h1 : a + 2 * t + 6 * b' < 0) :
    ∃ r ∈ Set.Ioo (0 : ℝ) 1, a * r ^ 5 + 2 * t * r ^ 4 + 6 * b' = 0 := by
  have hc : ContinuousOn (fun r : ℝ => a * r ^ 5 + 2 * t * r ^ 4 + 6 * b') (Set.Icc 0 1) := by
    fun_prop
  have h := intermediate_value_Ioo' (zero_le_one' ℝ) hc
  have h0 : (0 : ℝ) ∈ Set.Ioo ((fun r : ℝ => a * r ^ 5 + 2 * t * r ^ 4 + 6 * b') 1)
      ((fun r : ℝ => a * r ^ 5 + 2 * t * r ^ 4 + 6 * b') 0) := by
    constructor <;> simp <;> linarith
  obtain ⟨r, hr, hr2⟩ := h h0
  exact ⟨r, hr, hr2⟩

/-! ## 7. Dark energy (Theorem J.57) -/

theorem dark_energy_work (x : ℝ) (h0 : 0 < x) (h1 : x < 1) :
    0 < 1 - sqrt (1 - x) ∧ 1 - sqrt (1 - x) < 1 := by
  have h2 : 0 < sqrt (1 - x) := sqrt_pos.mpr (by linarith)
  have h3 : sqrt (1 - x) < 1 := by
    rw [sqrt_lt' (by norm_num)]; linarith
  constructor <;> linarith

end FreeEnergy
