# 156 (sharded) — singular-cell Galerkin diagonal entry with n = 512 … 8192 φ-subintervals

Same certificate as part 1 (`round2/156`, exact rational arithmetic, unchanged `s156c.py`/`s156_shard.py`/`verify.py`),
now with n = 512, 1024, 2048, 4096, 8192 and n/128 shards per n (128 subintervals per shard, about 40 s each), so every
job is short. The merge per n is part-1 `verify.py` (every subinterval exactly once; enclosure not wider than n = 64).
A final job prints all enclosures and their intersection (each is rigorous, so the intersection is too).

**Rigour label: exact.** **Local smoke test:** n = 512 and n = 4096, one shard each (1 s); merge logic is part 1's.
The q-off-diagonal entries are still not implemented (see part 1).
