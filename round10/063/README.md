# round10/063 — SRAM R04: exact maximal radius of the storage-guard / write-deadline test

Book p. 7340 (R04, Table 11): the integer bisection in r04_aging.py certifies the guard at
24.234 mV and states that 24.242 mV "is not certified by that test". The archived model files
(src/: sram.py, r02.py, transport.py, r04_aging.py; SHA-256 equal to the SRAM_R13 cumulative
manifest) are imported unchanged. radius.py brackets the exact supremal radius r* of the uniform
criterion (same V in a = 0.19 V and l = 0.20 V; all V, T, w in the declared box):
lower mode = adaptive interval cover (mpmath iv, dps 45) => r* > r_lo; upper mode = one explicit
(V, T, w) point at which an inequality fails in thin-interval evaluation => r* <= r_hi.
Monotonicity in r (H, Wd, Wu decreasing, t increasing) makes the admissible set [0, r*).
Smoke test with a non-rigorous float-interval stub: r_lo = 24.407071 mV, r_hi = 24.407353 mV,
critical point V = 0.311 V, T = 350 K, w = 0.391 V, binding inequality t < 100 ns.
Rigorous local run (same radius.py, with an outward-rounded 60-digit decimal interval backend in place
of mpmath.iv): r* > 24.406162 mV (1400 boxes), r* <= 24.407353 mV at the same critical point.
The GitHub job repeats both modes with mpmath.iv as an independent interval library.
Each mode runs in 0.5-1.5 min locally; internal deadline 14 min.
