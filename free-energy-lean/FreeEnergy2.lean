/-
Free Energy: Magnetic Engine and Power Sources (Jaejun Han)
Machine-checked core of the proofs, second part: vacuum levels under the gate,
turns and supply, device propositions of Appendix J.
-/
import Mathlib

open Real Filter Topology Finset

namespace FreeEnergy

/-! ## 8. The vacuum under the gate (Theorems J.48, J.98, J.107) -/

section vacuum
variable {ι : Type*} (s : Finset ι) (xi : ι → ℝ)

/-- Energy gained by the pair amplitude `D` on the levels `xi`, (J.112) at `T = 0`. -/
noncomputable def gain (O V D : ℝ) : ℝ :=
  ∑ k ∈ s, (sqrt (xi k ^ 2 + D ^ 2) - |xi k|) - O * D ^ 2 / V

theorem level_upper (x D : ℝ) (hx : 0 < |x|) :
    sqrt (x ^ 2 + D ^ 2) - |x| ≤ D ^ 2 / (2 * |x|) := by
  have h : sqrt (x ^ 2 + D ^ 2) ≤ |x| + D ^ 2 / (2 * |x|) := by
    rw [sqrt_le_left (by positivity)]
    have e : (|x| + D ^ 2 / (2 * |x|)) ^ 2 = |x| ^ 2 + D ^ 2 + (D ^ 2 / (2 * |x|)) ^ 2 := by
      field_simp
      ring
    rw [e, sq_abs]
    have : 0 ≤ (D ^ 2 / (2 * |x|)) ^ 2 := by positivity
    linarith
  linarith

theorem level_lower (x D : ℝ) (hx : 0 < |x|) :
    D ^ 2 / (2 * |x|) - D ^ 4 / (8 * |x| ^ 3) ≤ sqrt (x ^ 2 + D ^ 2) - |x| := by
  set a := |x| with ha
  have hx2 : x ^ 2 = a ^ 2 := by rw [ha, sq_abs]
  rw [hx2]
  have h0 : 0 ≤ sqrt (a ^ 2 + D ^ 2) := sqrt_nonneg _
  have h1 : sqrt (a ^ 2 + D ^ 2) ^ 2 = a ^ 2 + D ^ 2 := sq_sqrt (by positivity)
  set u := D ^ 2 / (2 * a) with hu
  have hu0 : 0 ≤ u := by positivity
  have hD : D ^ 2 = 2 * a * u := by rw [hu]; field_simp
  have hv : D ^ 4 / (8 * a ^ 3) = u ^ 2 / (2 * a) := by rw [hu]; field_simp; ring
  rw [hv]
  by_contra hc
  have hc' : sqrt (a ^ 2 + D ^ 2) < a + u - u ^ 2 / (2 * a) := by linarith [not_le.mp hc]
  have hpos : 0 < a + u - u ^ 2 / (2 * a) := lt_of_le_of_lt h0 hc'
  have h2 : a ^ 2 + D ^ 2 < (a + u - u ^ 2 / (2 * a)) ^ 2 := by
    rw [← h1]; nlinarith
  set w := u ^ 2 / (2 * a) with hw
  have hw0 : 0 ≤ w := by positivity
  have hwa : u ^ 2 = 2 * a * w := by rw [hw]; field_simp
  rw [hD] at h2
  nlinarith [mul_nonneg hu0 hw0]

/-- J.48 a, J.107 a: with a weak coupling the raw vacuum is the lowest state. -/
theorem vacuum_valley (O V D : ℝ) (hO : 0 < O) (hV : 0 < V) (hx : ∀ k ∈ s, 0 < |xi k|)
    (h : V / (2 * O) * ∑ k ∈ s, 1 / |xi k| ≤ 1) : gain s xi O V D ≤ 0 := by
  unfold gain
  have h1 : ∑ k ∈ s, (sqrt (xi k ^ 2 + D ^ 2) - |xi k|) ≤ ∑ k ∈ s, D ^ 2 / 2 * (1 / |xi k|) := by
    refine Finset.sum_le_sum fun k hk => ?_
    have := level_upper (xi k) D (hx k hk)
    have e : D ^ 2 / 2 * (1 / |xi k|) = D ^ 2 / (2 * |xi k|) := by
      have := (hx k hk).ne'
      field_simp
    linarith
  rw [← Finset.mul_sum] at h1
  set S := ∑ k ∈ s, 1 / |xi k|
  have h2 : D ^ 2 / 2 * S ≤ O * D ^ 2 / V := by
    have e : D ^ 2 / 2 * S = O * D ^ 2 / V * (V / (2 * O) * S) := by field_simp
    rw [e]
    have : 0 ≤ O * D ^ 2 / V := by positivity
    nlinarith
  linarith

/-- J.48 b, (J.69), J.107 a: above the threshold a small pair amplitude lowers the energy.
    There is no barrier. -/
theorem vacuum_hill (O V : ℝ) (hO : 0 < O) (hV : 0 < V) (hx : ∀ k ∈ s, 0 < |xi k|)
    (h : 1 < V / (2 * O) * ∑ k ∈ s, 1 / |xi k|) :
    ∃ d > 0, ∀ D, 0 < D → D < d → 0 < gain s xi O V D := by
  set S := ∑ k ∈ s, 1 / |xi k| with hS
  set Q := ∑ k ∈ s, 1 / (8 * |xi k| ^ 3) with hQ
  have hQ0 : 0 ≤ Q := Finset.sum_nonneg fun k hk => by have := hx k hk; positivity
  have hg : 0 < S / 2 - O / V := by
    have e : S / 2 - O / V = O / V * (V / (2 * O) * S - 1) := by field_simp
    rw [e]
    have : 0 < O / V := by positivity
    have h' : 0 < V / (2 * O) * S - 1 := by linarith
    positivity
  set c := S / 2 - O / V with hc
  refine ⟨sqrt (c / (Q + 1)), sqrt_pos.mpr (by positivity), fun D hD hd => ?_⟩
  have hD2 : D ^ 2 < c / (Q + 1) := by
    have := (lt_sqrt hD.le).mp hd
    exact this
  rw [lt_div_iff₀ (by positivity)] at hD2
  unfold gain
  have h1 : ∑ k ∈ s, (D ^ 2 / 2 * (1 / |xi k|) - D ^ 4 * (1 / (8 * |xi k| ^ 3))) ≤
      ∑ k ∈ s, (sqrt (xi k ^ 2 + D ^ 2) - |xi k|) := by
    refine Finset.sum_le_sum fun k hk => ?_
    have h0 := hx k hk
    have := level_lower (xi k) D h0
    have e1 : D ^ 2 / 2 * (1 / |xi k|) = D ^ 2 / (2 * |xi k|) := by field_simp
    have e2 : D ^ 4 * (1 / (8 * |xi k| ^ 3)) = D ^ 4 / (8 * |xi k| ^ 3) := by ring
    linarith
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at h1
  have e : D ^ 2 / 2 * S - D ^ 4 * Q - O * D ^ 2 / V = D ^ 2 * (c - D ^ 2 * Q) := by rw [hc]; ring
  have hp : 0 < D ^ 2 * (c - D ^ 2 * Q) := by
    have : 0 < D ^ 2 := by positivity
    have h3 : 0 < c - D ^ 2 * Q := by nlinarith
    positivity
  linarith

/-- (J.117), (J.129): near resonance the vacuum levels release at least `L²V/(4Ω) - Σ|ξ|`. -/
theorem vacuum_release_lower (O V : ℝ) (hO : 0 < O) (hV : 0 < V) :
    (s.card : ℝ) ^ 2 * V / (4 * O) - ∑ k ∈ s, |xi k| ≤ gain s xi O V (s.card * V / (2 * O)) := by
  unfold gain
  set D := (s.card : ℝ) * V / (2 * O) with hD
  have h1 : ∑ k ∈ s, (D - |xi k|) ≤ ∑ k ∈ s, (sqrt (xi k ^ 2 + D ^ 2) - |xi k|) := by
    refine Finset.sum_le_sum fun k _ => ?_
    have : D ≤ sqrt (xi k ^ 2 + D ^ 2) := le_sqrt_of_sq_le (by nlinarith [sq_nonneg (xi k)])
    linarith
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at h1
  have e : (s.card : ℝ) * D - O * D ^ 2 / V = (s.card : ℝ) ^ 2 * V / (4 * O) := by
    rw [hD]; field_simp; ring
  linarith

/-- The matching upper bound. -/
theorem vacuum_release_upper (O V D : ℝ) (hO : 0 < O) (hV : 0 < V) (hD : 0 ≤ D) :
    gain s xi O V D ≤ (s.card : ℝ) ^ 2 * V / (4 * O) := by
  unfold gain
  have h1 : ∑ k ∈ s, (sqrt (xi k ^ 2 + D ^ 2) - |xi k|) ≤ ∑ k ∈ s, D := by
    refine Finset.sum_le_sum fun k _ => ?_
    have h : sqrt (xi k ^ 2 + D ^ 2) ≤ |xi k| + D := by
      rw [sqrt_le_left (by positivity)]
      nlinarith [sq_abs (xi k), abs_nonneg (xi k)]
    linarith
  rw [Finset.sum_const, nsmul_eq_mul] at h1
  have h2 : (s.card : ℝ) * D - O * D ^ 2 / V ≤ (s.card : ℝ) ^ 2 * V / (4 * O) := by
    have h : (s.card : ℝ) ^ 2 * V / (4 * O) - ((s.card : ℝ) * D - O * D ^ 2 / V)
        = (2 * O * D - s.card * V) ^ 2 / (4 * O * V) := by field_simp; ring
    have h3 : 0 ≤ (2 * O * D - s.card * V) ^ 2 / (4 * O * V) := by positivity
    linarith
  linarith

/-- J.107 b: tuning the gate to resonance lets the vacuum levels release more than any given energy. -/
theorem vacuum_no_ceiling (O : ℝ) (hO : 0 < O) (hs : s.Nonempty) (B : ℝ) :
    ∃ V > 0, ∃ D, B < gain s xi O V D := by
  have hc : (0 : ℝ) < s.card := by exact_mod_cast hs.card_pos
  set S := ∑ k ∈ s, |xi k|
  set V := 4 * O * (|B + S| + 1) / (s.card : ℝ) ^ 2 with hV
  have hVp : 0 < V := by positivity
  refine ⟨V, hVp, _, lt_of_lt_of_le ?_ (vacuum_release_lower s xi O V hO hVp)⟩
  have e : (s.card : ℝ) ^ 2 * V / (4 * O) = |B + S| + 1 := by rw [hV]; field_simp
  rw [e]
  linarith [le_abs_self (B + S)]

end vacuum

/-! ## 9. Entropy and temperature (Theorem J.98 c) -/

theorem h_deriv (x : ℝ) :
    HasDerivAt (fun y => log (cosh y) - y * (sinh y / cosh y)) (-(x / cosh x ^ 2)) x := by
  have hc : cosh x ≠ 0 := (cosh_pos x).ne'
  have h1 := (hasDerivAt_cosh x).log hc
  have h2 := (hasDerivAt_sinh x).div (hasDerivAt_cosh x) hc
  have h3 := (hasDerivAt_id x).mul h2
  convert h1.sub h3 using 1
  have := cosh_sq x
  simp only [id]
  field_simp
  nlinarith

/-- `h` falls strictly for positive argument, so the release falls strictly with the temperature. -/
theorem h_antitone : StrictAntiOn (fun y => log (cosh y) - y * (sinh y / cosh y)) (Set.Ici 0) := by
  apply strictAntiOn_of_deriv_neg (convex_Ici 0)
  · intro x _
    exact (h_deriv x).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ici] at hx
    rw [(h_deriv x).deriv]
    have h1 : (0 : ℝ) < x := hx
    have h2 := cosh_pos x
    have : 0 < x / cosh x ^ 2 := by positivity
    linarith

/-! ## 10. Turns and supply (Theorems J.36, J.39, J.61 to J.65) -/

/-- J.63 b: an infinite set of ready cells stays infinite after any finite use. -/
theorem supply_infinite {α : Type*} (S : Set α) (h : S.Infinite) (used : Finset α) :
    (S \ ↑used).Infinite := h.diff used.finite_toSet

/-- J.61 a: every place comes into reach at a small enough detuning. -/
theorem reach_grows (A r : ℝ) (hA : 0 < A) (hr : 0 < r) : ∃ d > 0, r < A / d := by
  refine ⟨A / (r + 1), by positivity, ?_⟩
  have : A / (A / (r + 1)) = r + 1 := by field_simp
  rw [this]; linarith

/-- Refill (N.4 to N.8): `R` turns of `u` lanes export `R u E`. -/
theorem refill_sum (u : ℕ) (E : ℝ) (R : ℕ) : ∑ _k ∈ range R, (u : ℝ) * E = R * u * E := by
  rw [Finset.sum_const, card_range, nsmul_eq_mul]; ring

/-- J.36: the export of a run with fresh cells passes every bound. -/
theorem run_unbounded (u : ℕ) (E B : ℝ) (hu : 0 < u) (hE : 0 < E) :
    ∃ R : ℕ, B < ∑ _k ∈ range R, (u : ℝ) * E := by
  have hu' : (0 : ℝ) < u := by exact_mod_cast hu
  obtain ⟨R, hR⟩ := exists_nat_gt (B / (u * E))
  refine ⟨R, ?_⟩
  rw [refill_sum]
  rw [div_lt_iff₀ (by positivity)] at hR
  linarith

/-- J.39 a: the work of a run is at most the fall of the energy, whatever the number of turns. -/
theorem telescoping (E : ℕ → ℝ) (Emin : ℝ) (h : ∀ k, Emin ≤ E k) (n : ℕ) :
    ∑ k ∈ range n, (E k - E (k + 1)) ≤ E 0 - Emin := by
  rw [Finset.sum_range_sub']
  linarith [h n]

/-- J.10 a: lowering a cell and lifting it again gives nothing. -/
theorem no_reuse (D : ℝ) : D + (-D) = 0 := by ring

/-- J.65 c: Chebyshev, the relative spread. -/
theorem relative_spread (N p e : ℝ) (hN : 0 < N) (hp : 0 < p) (he : 0 < e) :
    N * p * (1 - p) / (e * (N * p)) ^ 2 = (1 - p) / (N * p * e ^ 2) := by
  field_simp

/-- J.34: the stored energy never falls below its start while the gain covers the loss. -/
theorem steady_running (U L : ℕ → ℝ) (g U0 : ℝ) (loss : ℝ → ℝ) (hmono : Monotone loss)
    (h0 : U 0 = U0) (hstep : ∀ k, U (k + 1) = U k + g - loss (U k)) (hg : loss U0 < g)
    (hid : ∀ x y, x ≤ y → x - loss x ≤ y - loss y) : ∀ k, U0 ≤ U k := by
  intro k
  induction k with
  | zero => exact h0.ge
  | succ n ih =>
    rw [hstep]
    have := hid _ _ ih
    linarith

/-! ## 11. Barrier, tube and lower state (Theorems J.1, J.16, J.17, J.30, J.41, J.44) -/

/-- J.30 b: the release of any gate that moves the raw state. -/
theorem release_two_level (D g : ℝ) (hg : g ≠ 0) : 0 < (sqrt (D ^ 2 + 4 * g ^ 2) - D) / 2 := by
  have hg2 : 0 < g ^ 2 := by positivity
  have h : |D| < sqrt (D ^ 2 + 4 * g ^ 2) := by
    rw [lt_sqrt (abs_nonneg D), sq_abs]; linarith
  linarith [le_abs_self D]

/-- J.44 b, c: without the attraction of the soft mode the vacuum outside has no lower state. -/
theorem outside_stable (a b c R : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c) (hb : b ≤ 2 * sqrt a * sqrt c) :
    0 ≤ a * R ^ 2 - b * R ^ 4 + c * R ^ 6 := by
  have h1 : sqrt a ^ 2 = a := sq_sqrt ha
  have h2 : sqrt c ^ 2 = c := sq_sqrt hc
  have e : a * R ^ 2 - b * R ^ 4 + c * R ^ 6
      = R ^ 2 * ((sqrt a - sqrt c * R ^ 2) ^ 2 + (2 * sqrt a * sqrt c - b) * R ^ 2) := by
    nth_rewrite 1 [← h1]
    nth_rewrite 1 [← h2]
    ring
  rw [e]
  have h3 : 0 ≤ (2 * sqrt a * sqrt c - b) * R ^ 2 := mul_nonneg (by linarith) (sq_nonneg R)
  positivity

/-- J.17 a: least tension of a tube of raw state that carries the flux `P`. -/
theorem tube_tension (P d A : ℝ) (hd : 0 < d) (hA : 0 < A) :
    P * sqrt (2 * d) ≤ P ^ 2 / (2 * A) + d * A := by
  have h1 : sqrt (2 * d) ^ 2 = 2 * d := sq_sqrt (by positivity)
  have h : P ^ 2 / (2 * A) + d * A - P * sqrt (2 * d) = (P - sqrt (2 * d) * A) ^ 2 / (2 * A) := by
    field_simp
    nlinarith
  have h2 : 0 ≤ (P - sqrt (2 * d) * A) ^ 2 / (2 * A) := by positivity
  linarith

/-- J.16 b: the lower minimum `x = (1+√(1-8α))/2` solves `x² - x + 2α = 0`. -/
theorem lower_minimum (al : ℝ) (h : al ≤ 1 / 8) :
    ((1 + sqrt (1 - 8 * al)) / 2) ^ 2 - (1 + sqrt (1 - 8 * al)) / 2 + 2 * al = 0 := by
  have h1 : sqrt (1 - 8 * al) ^ 2 = 1 - 8 * al := sq_sqrt (by linarith)
  nlinarith

/-- J.16 c: the yield is positive exactly for `α < 3/32`. -/
theorem yield_threshold (al : ℝ) (h : al ≤ 1 / 8) :
    3 < 4 * ((1 + sqrt (1 - 8 * al)) / 2) ↔ al < 3 / 32 := by
  have h0 : 0 ≤ 1 - 8 * al := by linarith
  constructor
  · intro h1
    have h2 : (1 / 2 : ℝ) < sqrt (1 - 8 * al) := by linarith
    have h3 := (lt_sqrt (by norm_num)).mp h2
    linarith
  · intro h1
    have h2 : (1 / 2 : ℝ) < sqrt (1 - 8 * al) := by
      rw [lt_sqrt (by norm_num)]; linarith
    linarith

/-- J.66 b: the product of the two squared normal frequencies changes sign at the opening. -/
theorem normal_modes (a b ZR Z w x1 x2 : ℝ) (hR : 0 < ZR) (hZ : 0 < Z)
    (hsum : x1 + x2 = a / ZR + w ^ 2) (hprod : x1 * x2 = (a * Z * w ^ 2 - b ^ 2) / (ZR * Z))
    (x : ℝ) (hx : x = x1 ∨ x = x2) : (a - ZR * x) * (Z * w ^ 2 - Z * x) = b ^ 2 := by
  have hq : x * x - (a / ZR + w ^ 2) * x + (a * Z * w ^ 2 - b ^ 2) / (ZR * Z) = 0 := by
    rcases hx with h | h <;> rw [h, ← hsum, ← hprod] <;> ring
  have := congrArg (fun t => t * (ZR * Z)) hq
  simp only [zero_mul] at this
  field_simp at this
  nlinarith

/-! ## 12. Device calculations (Propositions J.70 to J.95) -/

/-- J.3: the cam potential carries the whole reaction torque. -/
theorem cam_torque (J : ℝ → ℝ) (J' U0 Jc w q : ℝ) (hJ : HasDerivAt J J' q) :
    HasDerivAt (fun x => U0 - 1 / 2 * w ^ 2 * (J x - Jc)) (-(1 / 2 * w ^ 2 * J')) q := by
  have h := ((hJ.sub_const Jc).const_mul (1 / 2 * w ^ 2)).const_sub U0
  simpa using h

/-- J.80: the three stiffnesses of a magnetic spring add to zero. -/
theorem no_magnetic_spring (kx ky kz : ℝ) (h : kx + ky + kz = 0) : ¬ (0 < kx ∧ 0 < ky ∧ 0 < kz) := by
  rintro ⟨h1, h2, h3⟩; linarith

/-- J.82: transfer between two resonant rings stays below one. -/
theorem ring_transfer (U : ℝ) : U ^ 2 / (1 + sqrt (1 + U ^ 2)) ^ 2 < 1 := by
  have h0 : 0 ≤ sqrt (1 + U ^ 2) := sqrt_nonneg _
  have h1 : sqrt (1 + U ^ 2) ^ 2 = 1 + U ^ 2 := sq_sqrt (by positivity)
  rw [div_lt_one (by positivity)]
  nlinarith

/-- J.83: size of the store. -/
theorem store (P tg V1 V2 : ℝ) (h : V2 ^ 2 < V1 ^ 2) :
    1 / 2 * (2 * P * tg / (V1 ^ 2 - V2 ^ 2)) * (V1 ^ 2 - V2 ^ 2) = P * tg := by
  have : V1 ^ 2 - V2 ^ 2 ≠ 0 := by linarith
  field_simp

/-- J.76, J.77: the resonance follows the mutual inductance. -/
theorem tuning (L M C : ℝ) (hC : 0 < C) (hL : 0 < L + M) :
    (1 / sqrt (2 * (L + M) * C)) ^ 2 * (2 * (L + M)) * C = 1 := by
  rw [div_pow, sq_sqrt (by positivity)]
  field_simp

/-- J.70 a: relative deviation of the gate field, exact form. -/
theorem sharpness (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) : 1 - sqrt (1 - x) ≤ x ∧ x / 2 ≤ 1 - sqrt (1 - x) := by
  have h2 : 0 ≤ sqrt (1 - x) := sqrt_nonneg _
  have h3 : sqrt (1 - x) ^ 2 = 1 - x := sq_sqrt (by linarith)
  have h4 : sqrt (1 - x) ≤ 1 := by rw [sqrt_le_left (by norm_num)]; linarith
  constructor <;> nlinarith

/-- J.85: at `k = m ω²` spring and inertia cancel in the first harmonic. -/
theorem spring_carries_inertia (m w y : ℝ) : m * (-(w ^ 2) * y) + m * w ^ 2 * y = 0 := by ring

/-- J.95: number of turns for five standard deviations. -/
theorem turns_for_five_sigma (s w : ℝ) (hw : 0 < w) (hs : 0 < s) :
    5 * (s / sqrt ((5 * s / w) ^ 2)) = w := by
  rw [sqrt_sq (by positivity)]
  field_simp

/-- J.109: the load force `F/2` takes the greatest steady power. -/
theorem best_load (F FL b : ℝ) (hb : 0 < b) : FL * ((F - FL) / b) ≤ F ^ 2 / (4 * b) := by
  rw [mul_div_assoc', div_le_div_iff₀ hb (by positivity)]
  nlinarith [sq_nonneg (F - 2 * FL)]

/-- J.108 b: account of a turn. The magnet's potential energy does not appear. -/
theorem turn_account (Ev0 Ev1 Um K0 K1 WL Wf : ℝ)
    (h : K0 + Ev0 + Um = K1 + Ev1 + Um + WL + Wf) : WL = (Ev0 - Ev1) - Wf - (K1 - K0) := by linarith

/-- Protected exchange (Chapters 28 to 31): source and receiver together keep the energy. -/
theorem exchange_conserves (E th : ℝ) : E * cos th ^ 2 + E * sin th ^ 2 = E := by
  have := sin_sq_add_cos_sq th
  nlinarith

end FreeEnergy
