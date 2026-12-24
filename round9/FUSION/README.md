# FUSION (R32 continuous boundary gate): outward-rounded residual on the fixed R02 contour

Model, entirely from formulas printed in the manuscript: contour R = sqrt(9+6cos t), Z = 1.7 sin t (400);
sheet density f (401) with psi_a in [1.74476131889, 1.74476131891], mu = 4 pi 1e-7; plasma-sheet flux
S = trapezoid_N(f G_reg,2) + A0 J0 + A1 J1 + A2 J2 (405)-(407), with J0 from (403) and J1, J2 from the
Fourier series of Theorem 98 (truncated at n = 90 with explicit geometric tails); ring Green function by
the AGM (DLMF 19.8) with a rigorous tail and the monotonicity of g(k) = ((2-k^2)K-2E)/k in k;
twelve PF disks of Table 41 with every centre, radius and current enlarged by +-5e-7 (display rounding),
exact 16-point Gauss-Legendre in xi = (r/rho)^2 (rational node/weight enclosures) times exact 64-point
angular rule. Residual r_j = 1e6 sum_k I_k Gbar_k - S_j at theta_j = 2 pi j/N; free gauge c chosen optimally.

Arithmetic: IEEE binary64 with rounding mode +inf, lower bounds by negation; only + - * / sqrt in the loops.
Transcendental tables (sin, cos of 2 pi k/N, log|2 sin(pi k/N)|, pi, sqrt5) are produced by gen.py in
80-digit decimal arithmetic with explicit series tails and padded by 1e-45 before outward conversion.

verify.py adds the manuscript's proved terms: delta_Green = 2 zeta(3) B3 / N^3 (Theorem 99, B3 < 1509.625
from Theorem 101/Corollary 6), delta_PFdisk < 1.48351e-4 (Theorem 102) and the interpolation term
pi^2/(2N^2)(147.82 + 268) (R30 curvature, Theorem 101), and checks sup|e| < 0.00375 Wb/rad.

Local results (local_results/): N = 4096 -> sup|e| < 0.003479549; N = 8192 -> sup|e| < 0.003387772.
Both pass. The workflow reruns N = 8192 in 16 shards of 512 targets (about 1 min each; deadline 15 min,
partial lines flushed). check_S.py is an independent double-precision graded-quadrature sanity check of S.
Tiny local test: `python3 gen.py 256 && gcc -O2 -frounding-math -o cert cert.c -lm && ./cert 256 0 256 r256_0.txt
&& python3 verify.py 256 r256_0.txt` (the N = 256 bound is not meant to pass; it exercises the pipeline).
