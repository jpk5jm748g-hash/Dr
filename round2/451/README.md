# 451 — continuous-time slack / peak enclosure for the parked-support mooring model (validated tube)

**Open statement (p. 356, Table 19):** "Peak and slack fraction are sampled, not enclosed continuous-time extrema."
Round 1 proved the energy route cannot certify the single-line no-slack entries and named the missing tool: a
validated trajectory enclosure. This job is that enclosure, for the author's exact reduced model
(`a451/mooring_v8.py`: exact straight tension-only lines, nonlinear heave hydrostatics, the fitted radiation memory,
fixed wave realisation seed 121), on [0, 1500] s, for the 6 rows (Hs 6/10 m × T0 0.5/1.0/1.5 MN).

**Method (all steps rigorous).**
1. `cert451.c`: RK4 nodes (step h) and the C¹ cubic Hermite interpolant x~ of (x_j, f(x_j, t_j)) — an exact
   function. Its defect r = x~' − f(x~, t) is bounded on every step by max(|r| at the ends) + h²/8 sup|r''|, with
   r(t_j) enclosed in interval arithmetic and r'' enclosed with second-order interval Taylor jets over the step
   (Bernstein hulls of q~, q~', q~''). With an a priori box |e_q| ≤ EPS it also encloses, over every step box
   q~([t_j, t_j+h]) ± EPS, the Jacobian dg/dq, every line extension (taut iff > 0), the tensions, and |q0| < a.
2. `final451.py`: error e = x − x~ obeys e' = Ã e + B(φ(q~+e) − φ(q~)) + ΔA e − r with Ã the linear part at the centre
   stiffness H_mid. Small gain over the finite horizon: sup|e_q| ≤ ΓΛ sup|e_q| + R ρ (+ rounding terms), with
   R = ∫₀ᵀ|C e^{Ãτ}| dτ computed by propagating the two adjoint rows in a VERIFIED Lyapunov metric (non-expansive
   flow; Taylor propagator in extended precision with explicit truncation/rounding bounds). If ρ(ΓΛ) < 1 and the
   resulting bound ≤ EPS, the bootstrap closes (causality + continuity) and every line is taut on every step box:
   **no slack on [0, 1500] s in the exact model**, with continuous-time tension enclosures.
   Pass 2 shrinks EPS to 1.25 × the closed bound and closes again (sharper tension enclosures).

**Rigour label: interval** — binary64 with one-ulp outward widening of + − × / √; sin, cos, asin widened by 16 ulp
(libm assumption, as in round 1); final 2×2 closure in exact rationals.

**Expected outcome.** Rows with sampled slack (T0 = 0.5 MN both seas; Hs 10 m at 1.0 MN) cannot be certified as
"no slack" (they are not: the taut check fails, job exits 0 with NOT CERTIFIED in `result.json`). The other three rows
(Hs 6: 1.0 and 1.5 MN; Hs 10: 1.5 MN) are the targets.

**Runtime.** about 2.5 min (C, h = 0.0025, 600k steps) + 2 min (adjoint, 300k steps) per pass, two passes.
**Acceptance.** `result.json` verdict CERTIFIED; the workflow's merge job lists all six rows.

**Local smoke test (Hs 6 m, T0 = 1.0 MN, horizon cut to 60 s, h = 0.0025):** defect ρ_v ≤ 5.1e-5 m/s², small gain
ΓΛ = 0.40, closed bound |e_q0| ≤ 1.55e-4 m ≤ EPS = 1e-3: CERTIFIED no slack on [0, 60] s; min line tension
≥ 63 526 N (sampled 65 991 N). Full 1500 s is the Actions job.
