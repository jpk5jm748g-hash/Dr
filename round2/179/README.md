# 179: analytic projected pencil vs. archived rational polygon (outward-rounded comparison)

**What is certified.** Let M(k) = 2.5 I − 3 Σ_r [c_r(k) T_r + l_r(k) L_r] be the R10 projected seven-alias pencil
(8×8; M_n is the leading n×n block), defined from the archived basis V (`data/contour_samples_r10.npz['basis']`,
taken as exact data). Let P be the archived rational polygon (`data/polygon_vertices_r10.npz`, integers / 10¹²),
affine on each of the 192 base segments k_j → k_{j+1} (archived binary64 points, closed polygonal contour
around the rectangle 0.575…0.735, −0.03…−0.005). The jobs prove that on every base segment j and for n = 2, 4, 6, 8

  sup_{s∈[0,1]} ‖M_n(k(s)) − P_n(s)‖ < tol_{j,n},

where tol_{j,n} is the exact minimum of the Rouché tolerances (1−e)(1−r)/‖Y‖ over the accepted subsegments of
segment j (`tol179.py`, exact rationals). With the archived exact polygon certificate (`verify_polygon_r10.py`:
wind det P_n = 2) this gives, by Theorem 179 of the manuscript, **det M_n ≠ 0 on the contour and
wind det M_n = 2 for n = 2, 4, 6, 8.** (Norm: max row sum of |Re|+|Im|.)

This closes items (1)–(3) of the "what remains" list of 179. Item (4), the continuum comparison near 0.634 and
the all-shape Q optimum, is not touched.

**Rigour label:** interval (binary64 with outward rounding / a priori error bounds) + exact rational acceptance.
No libm assumption: every transcendental constant (π, twiddles e^{−2πij/n}, sinc weights, sin/cos(u_rR),
e^{ikR}, e^{0.03R}) is computed in exact integer ball arithmetic (`rig.py`, Python stdlib only, Taylor series
with explicit remainders, Machin π).

## How it works
1. `tol179.py` (exact): per-base-segment minimum tolerance tol_{j,n}. `data/verify_polygon_r10.py` (archived,
   exact Gaussian-integer Bareiss): wind det P_n = 2.
2. `build179.py` (≈45 s): recomputes the Fourier data with **dense DFT matrices** (three real-dgemm stages per axis,
   uniform a priori error bound γ_{K+2} per stage + twiddle-ball radius), forms the shell Gram sums T̃_r, L̃_r
   (400 630 shells) and a rigorous budget Σ_r|T_r − T̃_r| ≤ epsT (≈3·10⁻¹¹). It also bounds the second
   derivative: since c_r = ½ + k²G(k), G = ∫₀^R e^{ikr} sin(u r)/u dr,
   |c_r''| ≤ 2|G|+4|k||G'|+|k|²|G''| with |G^{(m)}| ≤ e^{0.03R}[r₀^{m+2}/(m+2) + R^{m+1}/((m+1)u)],
   and |l_r''| ≤ 6|vol|R²e^{0.03R}(1+|k|R)/(8πR³). By the PSD-majorant lemma ‖M''‖₂ ≤ 3Λ_n,
   Λ_n ≥ λ_max(Σ A_r T_r + B_r L_r) (exact rational LDLᵀ of μI − W). Λ₈ ≤ 28 782.
3. `cert179.py` (one shard): on each base segment, M is enclosed at t = i/m (m = 16) with interval c_r(k), l_r(k)
   for all shells and a priori bounded dgemm sums; the defect bound d_i(n) = ‖M_n − P_n‖ is formed and every cell
   is accepted iff, in exact rationals,
   max(d_i, d_{i+1}) + (h_j/m)²/8 · 3√(2n) Λ_n < tol_{j,n}.
4. `verify.py merge`: all shards certified, segments 0…191 covered once, polygon winding 2 for every rank.

## Jobs, runtime, output
`c179` × 16 shards (12 base segments each; tol ≈ 2 s, build ≈ 40 s, cert ≈ 70–90 s locally) and `m179` (merge:
archived polygon winding + `verify.py merge`, < 1 min). Each shard uploads `cert-179-<s>` (result_<s>.json, logs,
build179.json); the merge uploads `cert-179-merge`. In `result_*.json`, `worst_ratio[n]` is the maximum over cells
of (bound / tolerance); a value < 1 means certified with that margin.

## Local run (the full certificate, all 16 shards, same commands as the workflow)
CERTIFIED: all 3 072 cells of the 192 base segments pass, and the archived polygon winding is 2 for every rank.
The worst ratio (bound/tolerance) is 0.0552 / 0.2116 / 0.2244 / 0.2525 for n = 2 / 4 / 6 / 8, at segment 46
(the corner 0.735 − 0.03i). The worst defect is 2.03·10⁻³ against a tolerance of ≈ 1.2·10⁻². Gram-data budget
epsT ≤ 3.3·10⁻¹¹; Λ₂,₄,₆,₈ ≤ 22 970, 28 638, 28 727, 28 782. Each shard took ≤ 92 s, build 39 s. The merge was also
tested with one shard removed: it reports NOT CERTIFIED with exit 1.
