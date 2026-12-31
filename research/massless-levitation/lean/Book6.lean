import Mathlib

namespace MassBook
open Matrix

/-- Theorem 35.97: lower bound of the norm of a symmetric traceless gradient by its first row. -/
theorem t35_97_norm (a b c d : ℝ) : 3/2*(a^2+b^2) ≤ a^2 + 2*b^2 + (c^2 + d^2 + 2*0^2) ∨ a + c + d ≠ 0 := by
  by_cases h : a + c + d = 0
  · left
    have h1 : a = -(c+d) := by linarith
    subst h1; nlinarith [sq_nonneg (c-d), sq_nonneg b]
  · right; exact h

/-- Theorem 35.97: the rate of the residual acceleration at the balance point. -/
theorem t35_97_rate (χ μ g B S : ℝ) (hχ : χ ≠ 0) (hμ : 0 < μ) (hB : 0 < B)
    (hS : 3/2*(μ*g/(|χ| * B))^2 ≤ S) : 3*μ*g^2/(2*|χ| * B^2) ≤ |χ|/μ*S := by
  have hc : 0 < |χ| := abs_pos.mpr hχ
  have h1 : 3*μ*g^2/(2*|χ| * B^2) = |χ|/μ*(3/2*(μ*g/(|χ| * B))^2) := by field_simp; ring
  rw [h1]; exact mul_le_mul_of_nonneg_left hS (by positivity)

/-- Theorem 35.101: the gradient that carries a magnet and a further body. -/
theorem t35_101 (m ma g G Gs : ℝ) (hma : 0 < ma) (hg : 0 < g) (hs : 0 < Gs) :
    ma*g*G/Gs = (m+ma)*g ↔ G = (1+m/ma)*Gs := by
  constructor
  · intro h; field_simp at h ⊢; nlinarith [mul_left_cancel₀ hg.ne' (by linarith : g*(ma*G) = g*((ma+m)*Gs))]
  · intro h; rw [h]; field_simp; ring

/-- Theorem 35.106 (i): with constant currents there is always a growing solution. -/
theorem t35_106_grow (p q : ℝ) (hq : 0 < q) : ∃ s : ℝ, 0 < s ∧ s^4 + p*s^2 - q = 0 := by
  have h1 : 0 < Real.sqrt (p^2+4*q) - p := by
    have : |p| < Real.sqrt (p^2+4*q) := by
      rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_lt_sqrt (sq_nonneg p) (by linarith)
    linarith [le_abs_self p]
  refine ⟨Real.sqrt ((Real.sqrt (p^2+4*q) - p)/2), Real.sqrt_pos.mpr (by linarith), ?_⟩
  have h2 := Real.sq_sqrt (show 0 ≤ (Real.sqrt (p^2+4*q) - p)/2 by linarith)
  have h3 := Real.sq_sqrt (show 0 ≤ p^2+4*q by positivity)
  have h4 : ∀ t : ℝ, t^4 = (t^2)^2 := fun t => by ring
  rw [h4, h2]; nlinarith

/-- Theorem 35.106 (ii): the control law gives the fourfold pole. -/
theorem t35_106_pole (s l σ g K δ θ x : ℝ) (hσ : σ ≠ 0) (hg : g ≠ 0) (hx : s^2*x = -σ*g*θ)
    (hθ : s^2*θ = -K*(δ*θ+σ*x) + (K*(δ*θ+σ*x) - 4*l*(s*θ) - 6*l^2*θ + l^3/(σ*g)*(4*(s*x)+l*x))) :
    (s+l)^4*θ = 0 := by
  have h1 : s^2*(s^2*θ) = s^2*(- 4*l*(s*θ) - 6*l^2*θ) + l^3/(σ*g)*((4*s+l)*(s^2*x)) := by
    rw [hθ]; ring
  rw [hx] at h1
  have h2 : l^3/(σ*g)*((4*s+l)*(-σ*g*θ)) = -l^3*(4*s+l)*θ := by field_simp; ring
  rw [h2] at h1; linear_combination h1

/-- Theorem 35.105: the least heat equals the weight times the final speed of the shorted fall. -/
theorem t35_105 (G R W v : ℝ) (hG : G ≠ 0) (hR : 0 < R) (h : G^2/R*v = W) :
    R*(W/G)^2 = W*v := by
  subst h; field_simp; ring

/-- Theorem 35.104 (iii): the electrical power equals the mechanical power. -/
theorem t35_104 (n : ℕ) (I G : Fin n → ℝ) (v : ℝ) :
    ∑ k, (G k*v)*I k = (∑ k, I k*G k)*v := by
  rw [Finset.sum_mul]; exact Finset.sum_congr rfl (fun k _ => by ring)

/-- Theorem 35.104: one flux, the conversion amplitude is linear in the current. -/
theorem t35_104_time (I X h : ℝ) (hI : I ≠ 0) (hX : X ≠ 0) (hh : h ≠ 0) :
    (I*X/(2*h))*(Real.pi*h/(I*X)) = Real.pi/2 := by field_simp; ring

/-- Theorem 35.113: the threshold of the lock strength. -/
theorem t35_113 (F k m : ℝ) (hk : 0 < k) (hm : F^4/(16*k^3) < m) :
    2*F^2/k < 8*Real.sqrt (k*m) := by
  have h0 : 0 < k^3 := by positivity
  have h1 : F^4 < m*(16*k^3) := (div_lt_iff₀ (by positivity)).mp hm
  have h2 : F^2/(4*k) < Real.sqrt (k*m) := by
    apply Real.lt_sqrt_of_sq_lt
    rw [div_pow, div_lt_iff₀ (by positivity)]; nlinarith
  have h3 : 2*F^2/k = 8*(F^2/(4*k)) := by field_simp; ring
  rw [h3]; linarith

/-- Theorem 35.113, Step 3: the energy bound from Cauchy-Schwarz. -/
theorem t35_113_step (E F k : ℝ) (hk : 0 < k) (hE : 0 ≤ E)
    (h : E ≤ F*Real.sqrt (2*E/k)) : E ≤ 2*F^2/k := by
  rcases hE.eq_or_lt with h0 | h0
  · rw [← h0]; positivity
  have hs := Real.sq_sqrt (show 0 ≤ 2*E/k by positivity)
  have h1 : E^2 ≤ F^2*(2*E/k) := by
    rw [← hs, ← mul_pow]; exact pow_le_pow_left₀ hE h 2
  have h2 : E*E ≤ E*(2*F^2/k) := by
    have : F^2*(2*E/k) = E*(2*F^2/k) := by ring
    nlinarith
  exact le_of_mul_le_mul_left h2 h0

/-- Theorem 35.114, Step 1: the exchange operator squares to one on the two addresses. -/
theorem t35_114 {n : Type*} [Fintype n] [DecidableEq n] (U : Matrix n n ℂ)
    (h : U * Uᴴ = 1) (h' : Uᴴ * U = 1) :
    (fromBlocks 0 Uᴴ U 0) * (fromBlocks 0 Uᴴ U 0) = (1 : Matrix (n ⊕ n) (n ⊕ n) ℂ) := by
  rw [fromBlocks_multiply]; simp [h, h', fromBlocks_one]

/-- Theorem 35.114 (ii): the exchange conserves the internal energy. -/
theorem t35_114_energy {n : Type*} [Fintype n] [DecidableEq n] (U H : Matrix n n ℂ)
    (h : U * H = H * U) (hd : Uᴴ * H = H * Uᴴ) :
    (fromBlocks 0 Uᴴ U 0) * (fromBlocks H 0 0 H) = (fromBlocks H 0 0 H) * (fromBlocks 0 Uᴴ U 0) := by
  simp [fromBlocks_multiply, h, hd]

/-- Theorem 35.116, Step 4: the reflection of (x-y)/sqrt 2 exchanges x and y. -/
theorem t35_116 {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (x y : E)
    (hx : ‖x‖ = 1) (hxy : @inner ℝ E _ x y = 0) : x - (@inner ℝ E _ (x-y) x) • (x-y) = y := by
  have h1 : @inner ℝ E _ (x-y) x = 1 := by
    rw [inner_sub_left, real_inner_self_eq_norm_sq, hx, real_inner_comm, hxy]; norm_num
  rw [h1, one_smul]; abel

/-- Theorem 35.111 (ii): the settings bound the first part of the error. -/
theorem t35_111_set (g0 g ε h : ℝ) (hg0 : 0 < g0) (hg : g0 ≤ g) (he : 0 < ε) (hh : 0 < h)
    (he1 : ε < 4) : Real.exp (-(Real.pi*h*g^2/(Real.pi*h*g0^2/Real.log (2/Real.sqrt ε)))) ≤ Real.sqrt ε/2 := by
  have hs : 0 < Real.sqrt ε := Real.sqrt_pos.mpr he
  have hs2 : Real.sqrt ε < 2 := by
    rw [show (2:ℝ) = Real.sqrt 4 by rw [show (4:ℝ) = 2^2 by norm_num, Real.sqrt_sq]; norm_num]
    exact Real.sqrt_lt_sqrt he.le he1
  have hl : 0 < Real.log (2/Real.sqrt ε) := Real.log_pos (by rw [lt_div_iff₀ hs]; linarith)
  have hp := Real.pi_pos
  have e : Real.pi*h*g^2/(Real.pi*h*g0^2/Real.log (2/Real.sqrt ε)) = (g/g0)^2*Real.log (2/Real.sqrt ε) := by
    field_simp; ring
  have h1 : 1 ≤ (g/g0)^2 := one_le_pow₀ ((one_le_div hg0).mpr hg)
  have h2 : Real.sqrt ε/2 = Real.exp (-Real.log (2/Real.sqrt ε)) := by
    rw [Real.exp_neg, Real.exp_log (by positivity)]; field_simp
  rw [e, h2, Real.exp_le_exp]; nlinarith

/-- Theorem 35.111 (iii): repeated sweeps fail with a probability that tends to zero. -/
theorem t35_111_repeat (p : ℝ) (h0 : 0 ≤ p) (h1 : p < 1) :
    Filter.Tendsto (fun n : ℕ => p^n) Filter.atTop (nhds 0) := tendsto_pow_atTop_nhds_zero_of_lt_one h0 h1

/-- Theorem 35.107: height for which a cylinder has isotropic second moments. -/
theorem t35_107 (a h : ℝ) (ha : 0 < a) (hh : 0 < h) : a^2/4 = h^2/12 ↔ h = Real.sqrt 3*a := by
  constructor
  · intro e
    have : h^2 = (Real.sqrt 3*a)^2 := by rw [mul_pow, Real.sq_sqrt (by norm_num)]; linarith
    exact (pow_left_inj₀ hh.le (by positivity) two_ne_zero).mp this
  · intro e; rw [e, mul_pow, Real.sq_sqrt (by norm_num)]; ring

/-- Section 35.25: copper mass times heat does not depend on the current density. -/
theorem copper (r q N l J : ℝ) (hJ : J ≠ 0) : (r*N*l/J)*(q*J*N*l) = r*q*(N*l)^2 := by
  field_simp; ring

/-- Appendix, cesium: the balance on the axis has the stated solution. -/
theorem app_cs (q B b : ℝ) (hB : 0 < B) (hb : 0 < b) (hq : q^2 < 1) :
    let z := -(B/(2*b))*(q/Real.sqrt (1-q^2))
    2*b*z = -q*Real.sqrt (B^2+4*b^2*z^2) := by
  intro z
  have h1 : 0 < 1-q^2 := by linarith
  have hs := Real.sqrt_pos.mpr h1
  have h2 := Real.sq_sqrt h1.le
  have hz : 2*b*z = -(B*q/Real.sqrt (1-q^2)) := by simp only [z]; field_simp; ring
  have h3 : B^2+4*b^2*z^2 = (B/Real.sqrt (1-q^2))^2 := by
    have : 4*b^2*z^2 = (2*b*z)^2 := by ring
    rw [this, hz, neg_sq, div_pow, div_pow, h2]; field_simp; ring
  rw [h3, Real.sqrt_sq (by positivity), hz]; ring

/-- Appendix, plasma: the stress of the flow cancels the magnetic tension. -/
theorem app_alfven (r m Bi Bj : ℝ) (hr : 0 < r) (hm : 0 < m) :
    r*(Bi/Real.sqrt (m*r))*(Bj/Real.sqrt (m*r)) - Bi*Bj/m = 0 := by
  have h := Real.mul_self_sqrt (show 0 ≤ m*r by positivity)
  have e : r*(Bi/Real.sqrt (m*r))*(Bj/Real.sqrt (m*r)) = r*Bi*Bj/(Real.sqrt (m*r)*Real.sqrt (m*r)) := by
    field_simp
  rw [e, h]; field_simp; ring

/-- Theorem 35.98 (i): the mean over the two null vectors. -/
theorem t35_98 (T0 T1 Tp : ℝ) (h1 : 0 ≤ T0 + 2*T1 + Tp) (h2 : 0 ≤ T0 - 2*T1 + Tp) : 0 ≤ T0 + Tp := by
  linarith

end MassBook
