# 109 (stage 9): exact rank certificate for depth N+1, N = 101..116

Extends Theorem r7-109-exact (N <= 100) with the same method: for each N the gauge-reduced
N^2 x N^2 Jacobian of Phi = D_{N+1} W ... D_1 W over F_q (q least prime = 1 mod N above 10^6,
w of order N) is factored by blocked exact LU mod q (float64 matmuls, partial sums < 2^52).
det != 0 mod q gives complex rank N^2, hence L* = N+1 at that N.
One N per job (cost ~ N^6; N=100 took ~3 min locally, N=116 is estimated at ~7.5 min); internal
deadline 14 min, job timeout 20 min; the result is written as soon as the N finishes.
Memory: N=116 needs ~1.5 GB for the matrix. verify.py checks the field data for every N in
NRANGE (default 101,116) and cross-checks N=13 with plain elimination.
Local tiny test: `python3 run.py 5,6 60 && NRANGE=5,6 python3 verify.py --cross`.
