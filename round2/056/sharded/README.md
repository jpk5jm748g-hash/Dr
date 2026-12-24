# 056 (sharded) — RTD maximum efficiency: branch-and-bound over the Group-I leaves

**What is certified.** An exact upper bound on sup η_port for the archived stitched-spline reduced family (as part 1).
Start: Group-I bound 22.172241158 % (331 leaves, 540 certificates, replayed first). Lower bound unchanged (15.10862 %).

**Pattern (one workflow run per round, up to 4 rounds).** `bb056.py plan` takes the current exact leaf set, picks
the worst leaves (up to `PER_SHARD` × 256, only those above `TARGET`), deals them round-robin to ≤ 256 shards and
records the floor (= bound of the best unpicked leaf). Each shard runs the part-1 worst-first loop on its own
leaves only (reweight once with R7STEPS LP rounds, then split into 4), with an 8-min deadline, and stops early when its
local maximum is at or below the floor. `bb056.py merge` concatenates the shard steps (disjoint subtrees, so order
between shards is irrelevant) and `bb056.py verify` replays Group I + every new certificate with NO LP. The next round
is dispatched while the exact bound still improves and is above TARGET (0.20, the R7 solver's own floor).

**Rigour label: exact** (the author's tensor-Bernstein verifier; LP only proposes multipliers).

**Acceptance.** `NBINS=4 python3 rtd/i_refine.py --replay` (Group I) and `bb056.py verify` both pass; the printed
replay bound is the certified result; exit 0 iff it is ≤ the Group-I bound.

**Local smoke test.** plan (4 shards) → one shard, 70 s: the worst leaf reweighted 0.2217224 → 0.2084961 (10 s);
merge → verify replay OK, global bound 22.172241158 % → 22.172212559 %; re-plan: 262 leaves above 20 % on 256 shards.

**Round 2e: results collection.** No 056 result came back from round 2c (no run id in collect_run_ids.txt and no
artifact). The shard step now creates `out/` before running, has a verify step, and uploads with
`if-no-files-found: error`; the merge tolerates a missing shard (continue-on-error download), always uploads
`state056` (30 days) and `result056-r<k>` (90 days), and writes the replay verdict to the job summary. Runs are
named `round2c <item> r<round>`, so they can be found and passed to `round2-collect` (new dispatch input `runs`).
