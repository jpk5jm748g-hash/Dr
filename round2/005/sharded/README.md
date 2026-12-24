# 005 (sharded) — Q30 rows with s = 21/20 (a_r = 1/30), contours Ω_.01 and Ω_.014

**Why.** Part 1 (`round2/005`) ran each contour as 4 edges × 2 halves; the s = 21/20, Ω_.01 contour has a hard
stretch on edge 2 near s ≈ 0.574 (λ-root margin 1.9e-4) that does not fit a 20-min job. Here every edge is cut into
arcs, the arcs are dealt to up to 256 shards (8-min deadline each), and the uncovered gaps are re-planned and
re-sharded for up to 4 rounds (one workflow run per round, chained by `workflow_dispatch`).

**Method.** `q30s.py` is part-1 `q30.py` with three changes that do not touch the validity of an accepted segment:
a wall-clock deadline (the shard stops cleanly and records the last certified point `s_reached`), no crash on step
underflow (recorded as `stop`), and the SHA-256 of the eigen-congruence (λ, Y) in every shard json. One job computes
(λ, Y) once and every shard of every round uses that same file: the arg-increments of det S on different arcs only
add up to the winding of one function if S is built from one congruence (part 1 recomputed it in every shard, which is
only safe if all runners return bit-identical eigenvectors).

**Rigour label: interval (verified floating point)** — unchanged from part 1 (binary64 with a priori error bounds).

**Acceptance (`plan005.py final`).** For each contour: one eigen hash; every edge covered from s = 0 to 1 by arcs whose
end points chain with exact float equality; winding decided (|θ − 2πW| + err < 0.99π); (λ roots inside) + W = 4.
Exit 0 only if both Ω_.01 and Ω_.014 are certified.

**Output.** Artifacts `state005` (all arc jsons so far), `merge005-r<k>` (log, `merged_005_sc21_20.json`).
**Local smoke test.** eigen cache 24 s; one hard arc (edge 2, s ∈ [0.5625, 0.59375]) reached s = 0.56560 in 80 s and
stopped cleanly at its deadline; one easy arc (Ω_.014, edge 0, [0, 1/32]) complete in 31 s; re-plan and final verify
logic run on these (reports the gaps, NOT CERTIFIED as expected for 2 of 256 arcs).

## Round 2e additions

**Bordered determinant (from the G3 local code `q30d.py`).** The round-1..3 chain left exactly the two near-root
stretches open (r = .01, edge 2, s in (0.5761, 0.6260); r = .014, edge 2, s in (0.5515, 0.5933)). `plan005.py` now
marks the arcs of the windows r = .01: [0.55, 0.65] (mode λ = 1.0202915864086861) and r = .014: [0.45, 0.70]
(four modes) with `lamstar`; `q30s.py` (env `LAMSTAR`) then works with
T = [[I + W P' D'^{-1} P'^T, W P_J], [-P_J^T, D_J]], det T = Π_J(λ_j + h_s) det S, the Rouché margin through the
2×2 block inverse (S_c inverse bound), and `plan005.py final` subtracts the exact arg change of the explicit factors
(z − ζ)(z − ζ')/(1 + a_s z) along each bordered arc (50-digit mpmath; the zero must stay > 1e-9 from the arc).
The trace error uses min(||S0^{-1}|| ||S1||, 1 + q) · ||I − R S0||_* (both are valid: (S0^{-1} − R)S1 = (I − R S0)(I + X),
||X||_2 ≤ q); the G3 form 1 + q is what makes the bordered arcs converge.
Local test: bordered arc r = .01, edge 2 from s = 0.55 reproduces the G3 θ-trajectory (θ = 0.410349 at s = 0.563638).

**Directed-rounding replay (`DR=1`, `dr005.py`, workflow round2e item 005dr).** Removes both allowances of A3.tex:
(a) every spectral norm (||K_r||, ||C_r||, ||S0^{-1}||, ||S_c^{-1}||, ||P_J||, λ_max(P diag(c) P^T)) is a PROVED upper
bound: the eigensolver only proposes μ; μI − H − δI is factored by Cholesky and the residual is enclosed with the
a priori product bound |fl(LL^H) − LL^H| ≤ γ|L||L|^H (Higham Lemma 3.1/3.5, any summation order), so no LAPACK
backward-error constant enters (Gershgorin fallback if the factorisation fails). Formation errors: ||fl(M^H M) − M^H M||
≤ γ ||M||_F^2, ||fl(P c P^T) − P c P^T|| ≤ γ Σ c_j ||p_j||^2. (b) h_s, α, β, (z + a_s)g are evaluated exactly in
rationals at each float z (exact a_s = 1/500, a_r = 1/30, g = 4/25) and the difference to the binary64 value is used
in place of EPS = 1e-14. The replay runs all four Q30 contours (s = 1 and 21/20, Ω_.01 and Ω_.014; `SCS=1,21/20`,
`REQUIRE_DR=1`: only DR arcs count). Local test: an arc of s = 21/20, Ω_.014 gives the same θ in DR mode, with a
smaller error (1.8194e-4 vs 1.8318e-4) and 7 s instead of 5 s; vlmax/vnorm2 bounds exceed the true values by 2e-10
(relative) on random 5..485 matrices. Rigour label of a DR certificate: verified floating point with proved
spectral bounds and exact scalar evaluation; remaining premises: Higham's γ_n bounds (cited) and IEEE-754 binary64.
