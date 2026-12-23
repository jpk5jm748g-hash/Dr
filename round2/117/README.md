# 117: certified (E, q) interval quadrature of the Au subgap heat. NOT IN THE WORKFLOW (unfinished)

**Status: skipped.** The programs here are the parts that were built and checked. In local timing they do not
reach a certificate within the per-job limit, so no job runs them.

## What is here, and what was checked
- `q117.c`: an interval integrand and an adaptive **order-0** box quadrature on (E, x = q·d) ∈ [0, 0.36] × [0, 4]
  (evanescent) and (E, u) ∈ [0, 0.36] × [0, 1] (propagating), for both polarisations. Slabs are E-slabs s/K
  with K a power of two (the grids nest exactly). Rigour label if completed: interval + libm assumption
  (exp/expm1/cos/sin within 4 ulp).
  - Below the gap, ξ is written in a form without cancellation:
    ξ = 16 Re Y_h Re Y_b |e| / |N|², with
    Re Y_in = Re Y_b / |C − i Y_b ε S₀|² (the identity C² + S₁S₀ = 1).
    The common factor q of N is cancelled, so the form is regular at q = 0 and u = 0. If InAs is evanescent on
    the whole box, (C, S₀, S₁) is replaced by (1, tanh(st)/s, −s tanh(st)) and ξ is multiplied by sech²(st).
  - ε k₀² and 1/ε are written so that they are regular at E = 0.
  - 0 ≤ ξ ≤ 1 is intersected. This is the passivity bound. Im r ≥ 0 because Re Y ≥ 0:
    Re(z/ε) = Re z (|z|² + k_∥²)/(k₀²|ε|²) ≥ 0. Then the elementary inequality
    |1 − ab|² ≥ 4 Im a Im b holds for Im a, Im b ≥ 0. Proof: put X = Re a Re b and P = Im a Im b. If X ≥ 0 the
    difference is ≥ ((1−X) − P)² ≥ 0. If X < 0 it is ≥ (1+P)² − 4P ≥ 0.
- `check117.py`: a floating cross-check of the interval integrand against the archive's own formulas
  (`reproduce_r8.layer_spectrum`). Over 300 random points the midpoint agrees to 9·10⁻¹¹ relative.
- `tail117.py`: the archived exact-rational tail bound (Theorem I.117) with the cutoff X as a parameter. With
  X = 4 the heat omitted for q·d > 4 is < 10^−63.7 W/m², and all of the script's assertions pass. This is why the
  quadrature domain can stop at x = 4.

## Why it is not finished
Below the gap the lossless InAs film carries narrow guided-mode resonances near the InAs light line
(for example E ≈ 0.118 eV, x ≈ 0.305, where the density rises from about 470 to 2500 within Δx ≈ 0.007). The
order-0 enclosure needs boxes of about 2·10⁻⁶ eV × 4·10⁻⁶ there. Measured locally:
- one E-slab of width 0.36/4096 at density threshold τ = 4 did not finish in 300 s (2.3·10⁷ boxes);
- even τ = 64 on slabs of 0.36/256 did not finish in 90 s, at depths of up to 49.

With 256 jobs × 10 min this does not close. A certificate needs a first-order method: a Taylor model or
mean-value form with interval gradient enclosures (∫_box f = area·f(mid) ± area·(h/4)·rad∇f), or a
resonance-aware change of variables.
