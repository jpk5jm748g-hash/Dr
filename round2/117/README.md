# 117: certified (E, q) quadrature of the Au-backed subgap heat Q_back,subgap (R8 model) — first-order integrator

**Program:** `q117t.c` (integrand of round2b `q117.c`, unchanged, plus an interval forward-mode gradient).
On a box B with centre m, `∫_B f ∈ area·f(m) + area·Σ_i rad(G_i)·h_i/4·[−1,1]` (mean-value form: ∫_B (x−m) = 0,
∫_B |x_i−m_i| = area·h_i/4; G = interval enclosure of ∇f on B; a 2-ulp correction covers the rounding of m). Where the
gradient is not enclosable (e.g. sqrt at 0 near E = 0) the order-0 enclosure area·f(B) is used. Adaptive bisection on the
axis with the larger error term until the box error ≤ τ·area (τ = 1) or ≤ 1e-7 absolute.
Special functions with derivative enclosures: slab (C, S0, S1) by series for |a|t² ≤ 2, trig for a t² > 1, tanh form
for a t² < −1 (exact identities, derivatives d/da); φ(x) = (1−e^{−2x})/(2x) (series / closed form, −1 ≤ φ' ≤ 0);
sinc (alternating series); Bose f(y) = y/expm1(y) (Bernoulli series with remainder ≤ 3e-4 y⁵ for y ≤ 0.5).
Rigour: interval (outward nextafter) + libm assumption (exp/expm1/cos/sin/log within 4 ulp, widened).
Domain [0, 0.36] eV × (x = q d ∈ [0, 4] evanescent, u ∈ [0, 1] propagating); q d > 4 is covered by `tail117.py`
(exact rational, < 10^−63.7 W/m², added as 1e-60).

**Sharding:** 2048 E-slabs × {ev, prop} = 4096 pieces, 16 per job (256 jobs, all cores, 9-min budget). A piece not
finished is split into 4 children (2× in E and in v) next round; up to 4 rounds (merge job dispatches the next).
**Acceptance (`run117.py final`):** no pending piece; per part the pieces are dyadic rectangles with exact index-area 1
and pairwise disjoint (exact integer check) ⇒ partition; slab endpoints are the nested binary64 values (s·EG)/K;
exact rational sum of the piece enclosures + tail; certified iff width ≤ 10 W/m². The output also reports whether
the archived quadrature values (n = 160/320/640/960: 8420.98, 8195.64, 8422.71, 8400.92) lie inside the enclosure.
**Checks done locally:** gradient vs central differences at 200 random points and across the InAs light line
(rel. 1e-5); `check117.py` (float integrand vs archive formula, round2b); full pipeline smoke (K = 16, loose τ):
coverage + merge + final OK. Timing: 1/256 E-slabs take 10–300 s at τ = 2 on one core (heaviest near E_G).
