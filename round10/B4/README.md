# round10/B4 — MEMS gyroscope R50: outward-bounded hypothesis (1) of Theorem 66.1

Book pp. 8596-8598: Theorem 66.1 (periodic continuation) and the force implication (9) assume that
the whole-box affine reference bounds d_a,wall < 23.602898 nm and max_j |z_a,j| < 0.40613850 V are
genuine enclosures; the archived r49_gain055_affine_derivative.py evaluates them in binary64 only
and bounds the phase-sampling error with a grid-maximum of the derivative.
cert_b4.py recomputes the same quantity for the same frozen model (arch/: the archived R43 model
module, the R50 exact-dyadic process-box module and the seven R43/R36 data files, byte-identical to
the cumulative archive): exact rational residuals of the 20 float resolvent proposals, exactly
verified M-matrix remainder, exact first-order coefficient enclosures, and a phase supremum with an
explicit binary64 rounding budget, an entrywise-verified trig table and a global Lipschitz bound.
Local result (N = 65536, about 15 s): wall < 23.5955603 nm, voltage < 0.40558206 V; hypothesis (1)
holds. The GitHub job repeats N = 65536 and N = 262144.
