# 032: exhaustive certified enumeration of the 4-objective frontier (60-task R10 instance)

**Reduction:** (a) 288 per-copy types (`types032x.py`, author's `build`, memory/error relaxed) → 108 by exact type
dominance (same op DAG and machines, durations ≤, D, C, err, memory ≤: the dominating type can replace the other in any
schedule). (b) Multisets enumerated in canonical order, sharded by prefixes (pairs, then refined). A node is pruned if,
for every final error q, a verified feasible vector a satisfies a ≤ (12 L + D_lo(q), L, L + C_lo(q), q) with L a load
+ head/tail lower bound and D_lo, C_lo exact suffix DP minima. At a leaf: one-machine preemptive (Jackson) bounds;
upper bound by list scheduling + Giffler–Thompson decoding + local search; if UB = LB the makespan is exact; else the
multiset is OPEN and goes to the exact solver (DFS over active schedules, JPS bounds, copy-symmetry breaking).
Every new vector is re-verified in the merge with the author's `build/verify` (`plan032.py`).
**Certified iff** no pending prefix and no OPEN multiset remains; the frontier is then the nondominated set of the
archive + verified pool. Rounds chained up to 8 (merge dispatches the next).
**Honest status:** the pipeline runs end to end locally, but almost every surviving leaf is OPEN (e.g. LB 80 vs best
found 82–88): the Jackson bound is weak against the bus/accelerator coupling, and the exact DFS does not close gaps of
several ms within 2·10⁶ nodes. Knuth estimate with the archive as pool: ~10¹⁰ nodes, ~6·10⁷ surviving leaves. Expect a
red verdict with an explicit OPEN list unless stronger bounds are added; nothing is claimed beyond what is verified.
`author/` holds the four author files needed (scheduler.py, integer_certificate.py, instance.json, archive csv).
