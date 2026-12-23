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
