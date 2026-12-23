# 138 — independent full re-run of the c138 branch-and-bound

**What is certified.** J* ∈ [0.314348881928526, 0.314348881929086] for the 9-parameter, two-hidden-unit probit network
objective J of item 138 on the reduced domain (β1, β2 ≥ 0): `bb138m` proves J(θ) ≥ U (the largest upper enclosure over
the 4 strict-KKT corners) everywhere by vertex relaxation + interval-gradient monotonicity reduction to faces/corners.
`bb138` (relaxation only) re-certifies the lower levels 0.31, 0.313, 0.314. `gradcheck` compares the gradient
enclosure with central differences (sanity only, not part of the proof).

**Independence.** Fresh build on GitHub's runner, with both gcc and clang (`-O3 -march=native -ffp-contract=off`);
round 2 used one local gcc build. Same source code (round 2: bb138m.c, deriv138.c, iv.h, bb138.c).

**Rigour label: interval, with a libm assumption.** Outward rounding by 2 ulp per operation; Φ from glibc `erfc` with
absolute slack 1e-13 and φ from `exp` with relative slack 1e-13 (assumption: libm accurate to that level);
vertex-sum margin 1e-12.

**Runtime.** bb138m: about 2 min; bb138 at 0.314: about 5 min.

**Acceptance.** `verify.py full log`: the log says CERTIFIED and the printed J* enclosure lies inside the manuscript
interval. `verify.py target:0.314 log`: "target 0.314000 CERTIFIED".

**Output.** `cert-138-*` artifacts hold the logs.
