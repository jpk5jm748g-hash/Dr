# 334 — open-ellipsoid partition and body-size optimisation (PERMAG, Theorem 28.1)

**What is certified (exact rational).** For prolate spheroids (a, a, m a) — a from 1.5 to 30 nm, m from 1.25 to 12 —
the best partition found in a richer family than round 1: non-uniform slabs, each either n equal sectors or a central
regular k-gon prism with k petals (all cells = ellipsoid ∩ half-spaces, hence convex), with
B_dense = min_i V_i (C_i − Z)²/C_i, C_i = min(K, A π²/diam_i²) (Payne–Weinberger/Bebendorf), every diameter bounded
above and every volume below in rationals (π enclosed, sin/cos by alternating Taylor bounds, isqrt).
Search: a dynamic programme over a z-grid from the tip to the equator with bisection on B (floating point, only
proposes); acceptance: exact re-evaluation of every cell. The merge re-evaluates the best partition independently.

**Rigour label: exact.** Constants and N_z bound as round 1.

**Acceptance.** exit 0 iff the best certified B exceeds round 1's 0.399086 eV; the table of the best bodies and
the value for the round-1 body (5, 5, 25) nm are printed.

**Finding to keep in mind (local smoke test, grid 100–120).** For a fixed body the richer family moves the value
only slightly (round-1 body: 0.39890 eV on the coarse local grid vs 0.399086), but the body size matters a lot:
a = 3 nm, m = 1.5 already gives 0.4379 eV. Theorem 28.1 with one cell (the whole small body) gives at most about
V(C−Z)²/C, so "optimising the body size" drives toward small single-domain particles; the job reports the whole
(a, m) table so the manuscript can state the scope it wants.
