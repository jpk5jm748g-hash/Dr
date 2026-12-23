# 005 — Q30 rows of Table 37 (relaxed a_r = 1/30, strict a_s = 1/500), value shifts 0 and +5 %

**Why this job exists.** The round-2 text (G3_005.tex, Theorem "Q30 rows") states that all four Q30 entries are
certified (count 4 in Ω_.01 and Ω_.014 for s = 1 and s = 21/20). The local logs support only the s = 1 rows:
`run_1_0.01.log` and `run_1_0.014.log` finish with winding −4, count 4. For s = 21/20 the Ω_.01 run stopped with an
`AssertionError` (step underflow on edge 2 near s ≈ 0.574; the λ-root margin there is only 1.9e-4), and the Ω_.014 log
is truncated before the end. So the s = 21/20 rows still need a finished run. This job does all four.

**Method (unchanged q30.py).** Eigen-congruence of the uniform-form pencil, Sylvester factorisation
det M = Π(λ_j + h_s) det S(z) with S = I_484 + W P D⁻¹ Pᵀ, exact-rational count of the explicit roots, certified
arg-increments of det S by trace-log with a Schur remainder, and a Rouché/Woodbury homotopy for the congruence
residual. Changes from round 2: file paths only, the step-underflow threshold is the env variable `MINSTEP`
(default 1e-10; the workflow uses 1e-13) and the per-segment error cap `ERRSEG` (default 5e-4). Neither changes the
validity of an accepted segment; they only let the step control go further before giving up.

**Rigour label: interval (verified floating point)** — IEEE binary64 round-to-nearest with explicit a priori error
bounds on every floating quantity used in a decision; spectral norms with a 1e-8 relative margin (same model as
the Q500 certificate).

**Sharding.** Each contour is split into 4 edges × 2 halves (s ∈ [0, 0.5], [0.5, 1]). Arg-increments add.

**Runtime.** s = 1: about 5 min per contour locally (whole contour). s = 21/20, Ω_.01: unknown (hard edge).

**Acceptance (`verify.py sc ar r 4 dir`).** All 8 shards present and chaining to cover each edge, the winding is
decided (|θ − 2πW| + err < 0.99π), and (λ roots inside) + W = 4. Any other outcome exits 1 and is reported.

**Output.** `cert-005-*` artifacts: shard jsons `q30_*.json`, logs, and `merged_005_*.json`.
