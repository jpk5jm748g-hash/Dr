# 054 — closed-loop close-tone cubic IIP3 proxy, interval branch-and-bound at 1.05 / 1.06 / 1.07 mW

**What is certified.** For the Theorem-5 candidate (Rb = 80 Ω, L = 0.82 nH, gm = 0.15/1.01 S; ±1 % on 1/Rb, L, gm;
0 ≤ Cgd ≤ 0.025 pF; f ∈ [1, 6] GHz; Rs = 50 Ω, Vst = 0.35 V, Cg = 0.35 pF, Co = 0.25 pF, G = gm/30 + 0.02 S) the
closed-loop cubic proxy satisfies P_IIP3 ≥ T, i.e. the polynomial residual
`Vst^4 |N|^2 |P|^6 − (6 Rs gm T)^2 |Gs|^6 |D1|^2 > 0` on the whole 5-D box.
Round 2 certified T = 1.0 mW (15,612,195 boxes). This job tries T = 1.05, 1.06 and 1.07 mW (float minimum ≈ 1.078 mW at
f ≈ 4.65 GHz, so 1.07 mW is close to the true minimum and may not finish).

**Rigour label: interval.** binary64 interval arithmetic; every endpoint of every + − × is widened outward by one ulp
(`nextafter`). This relies only on IEEE-754 correct rounding of the basic operations (no libm call is used).
Compiled with `-ffp-contract=off` so the compiler cannot fuse operations behind the widening.

**Sharding.** Shard j of K covers f ∈ [1 + 5j/K, 1 + 5(j+1)/K] GHz (the other four coordinates use the full box).
Neighbouring shards use the bit-identical endpoint, and `mk()` widens every box outward, so the union covers [1, 6].

**Runtime.** 1.0 mW: about 1 min total on one core. 1.05 mW: about 1 min per hard shard (K = 16) locally.
1.06 / 1.07 mW: unknown; each shard has a 330-min internal deadline (it then stops and reports
"TIMEOUT: NOT certified" with the certified volume fraction).

**Acceptance.** Shard: `result.json` has `"certified": true` (every leaf box has a strictly positive outward lower
bound). Merge (`verify.py merge T K dir`): all K shards present, all certified, and the f-intervals abut exactly
and span [1, 6]. Only then is "P_IIP3 ≥ T on the whole box" printed and exit code 0 returned.

**Reading the output.** `cert-054-<T>-<shard>/result.json`: boxes, leaves, `min_lower_residual`,
`certified_volume_fraction` (1.0 when done). The merge job log prints one line per T.

Local smoke test: `gcc -O3 -march=native -ffp-contract=off -o cert054s cert054s.c -lm; ./cert054s 0.001 11 16 60`.
