# A26: uniform phase-derivative bounds (255) at ±0.1°

**Claim certified (if green):** for f ∈ [1705, 1795] MHz, the R16 nine-variable box (8 entries ±1e-5 relative, ψ ± 1e-5 rad)
and six independent pump phase errors |δ_j| ≤ 0.1°: Σ_j|∂_{δ_j}S_rv| < 0.83843509 and Σ_j|∂_{δ_j}S_fw| < 0.97695177
(infinite signed-harmonic chain). By (255) of the manuscript this gives 40-dB isolation and 0.5-dB IL on the whole
15-variable box (a matched passive filter |H| ≤ 1 does not increase the derivative bound).
**Model:** the authors' 3×3 Kirchhoff–Floquet chain (`src/r16_joint_15d_interval.py`); a float re-implementation with
N = 8 reproduces the manuscript's sampled maximum 0.68139505 exactly; ∂S = −c2 Σ_k (Y_k ∂V_k X_{k+1} + Y_{k+1} ∂V_k^H X_k)
checked against finite differences (1e-10).
**Program `a26d.c`:** per (f-box × phase cell) a verified dense solve of the truncated block-tridiagonal system
(|n| ≤ N = 8, 51×51 complex): float preconditioner R, E = RQ − I enclosed, componentwise Neumann bounds for the carrier
columns/rows and the end-block columns of Q^{-1}. Infinite tails: tail inverses ‖L_m‖ ≤ 1/(C v_m² − K) with C = 0.66
(Theorem r17positive: C(t) ⪰ 0.66447 I for phase errors ≤ 0.6°) and K = 8·10⁶ + 6 f0 mL_max r (9-box constant of
`r16_interval_9box.py` + Weyl); the end correction X∞ − X^N = (Q_N−W)^{-1} W X^N is bounded through the 6×6 end block
of Q_N^{-1}; tail links by a geometric majorant (ρ = 2(f0 mL + x v²)/(C v² − K) < 0.9). Arithmetic: outward-rounded
binary64 intervals, libm cos/sin/exp widened by 4 ulp.
**Sharding:** 256 jobs, each 0.3515625 MHz (exact) = 18 f-boxes × 2⁶ phase cells. Merge: all shards certified and
the ranges tile [1705, 1795] exactly.
**Local smoke:** shard 0 certified in 79 s (sup 0.7150 / 0.4257); worst sampled frequency box [1794.98, 1795]:
0.7722 < 0.8384 (true value there 0.6814).
