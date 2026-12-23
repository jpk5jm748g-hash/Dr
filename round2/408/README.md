# 408 — whole geometry box for the incremental twist benefit (common uncertainty)

**Open part (round 1):** "geometry is certified at the corners only … the interior of the geometry box (a monotonicity
proof …, or a correlated sensitivity enclosure of the difference)".

**What is certified.** At the R9 common control (12 kg/s, 330.4 K, 326.525 K), for EVERY common geometry factor
triple (grout, enhancement, drag) ∈ [0.99499, 1.00501]³ (⊇ the ±0.5 % box) and EOS/temperature perturbations of the
tight box (e = 1e-4, t = 0.01 K) and, separately, the wide box (1e-3, 0.05 K), applied commonly to both designs:
combined minus conductive-only mean net power > (certified minimum printed), in the frozen-kernel model.

**Method.** Branch-and-bound over dyadic sub-boxes Q. For each Q the archived R12 `FlowModel` is built for each design
with interval hydraulic parameters over Q (mpmath iv), the author's approximate thermal response at the centre of Q,
and the author's a posteriori residual majorant (which covers every geometry in Q); round-1 `inc()` (the R9
active-pinch argument, adverse endpoints) gives a lower bound valid on Q. Boxes are split 8-fold until the bound ≥
GOAL (6.5 W) or depth 14; leaves are distributed over ≤ 256 shards (8-min deadline), merged and re-planned for up
to 4 rounds. The final check verifies that the leaves tile the root box exactly and that every leaf bound is > 0.

**Rigour label: interval** within the archive's conventions (frozen kernel, finite EOS menu; mpmath interval
hydraulics on Actions — locally a 4-ulp float interval stand-in was used because mpmath/numba are not installed here).

**Local smoke test (stand-in intervals, GOAL 3 W, 4 shards × 20 s):** both covers complete (512 leaves each, exact
tiling), certified increment ≥ 4.4006 W (tight) and ≥ 4.3536 W (wide) on the WHOLE box — already a box certificate
of positivity; Actions pushes toward 6.5 W (corners: 7.15–7.50 W).
