# round9/B8: delay-robust stability of the GaN buck type-III voltage loop

Model (book Part 11, block B8): averaged three-phase buck, duty-to-output H(s), compensator
K(s) = wI (1+s/wz)^2 / (s (1+s/wp)^2) with wI = 3248042325/2885794, wz = 2130000/113,
wp = 71000000/113 rad/s, parameter box L in [17.6,26.4] uH, C in [176,400] uF, r in [2,30] mOhm,
RL in [0,15] mOhm, g in [0,1.25] S, Vin in [44,52] V. Loop with PWM/sampling delay: K H e^{-s tau}.

Claim checked: for every tau' in [0, tau] and every parameter in the box, D0(jw) + N(jw) e^{-j w tau'} != 0
for all w >= 0 (D0 = s (1+s/wp)^2 D(s), N = wI Vin (1+s r C)(1+s/wz)^2). With the delay-free Hurwitz
certificate of block B8 and continuity of the roots of retarded quasipolynomials, this gives closed-loop
stability for all delays up to tau.

Method: interval arithmetic (round-to-nearest, each result widened by one ulp outward; cos/sin by
Taylor enclosures; no libm in the certificate), adaptive bisection of the 7-dimensional box
(6 parameters x omega). A cell passes if |N| != |D0| is proven, or the phase of -D0 conj(N) is proven
outside [-w_max tau, 0]. tau = 5.0 us is certified locally in 11 s (5.29e6 cells). This job tries
tau = 5.25, 5.5, 5.6, 5.65 us (corner sweep, non-rigorous: smallest margin about 5.67 us), 48 omega slices each (192 shards), depth 90, internal deadline 840 s.

Local test: `gcc -O2 -o b8delay b8delay.c -lm && ./b8delay 5e-6 1 1e9 60 2` (11 s, PASS).
Output: artifact "b8-verify" (verify.txt) with the largest certified delay.
