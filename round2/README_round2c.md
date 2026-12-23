# Round-2 certifications, part 3 (`round2c-certificates`)

Adds to branch `round2-certs` of jpk5jm748g-hash/Dr (part 1 = `round2/` + `.github/workflows/round2.yml`, untouched).

## Push
```
cd Dr && git checkout round2-certs
cp -r /path/to/round2c/round2/* round2/            # new folders + round2/<ID>/sharded/ (part-1 files untouched)
cp /path/to/round2c/.github/workflows/round2c.yml .github/workflows/
git add round2 .github/workflows/round2c.yml && git commit -m "Round-2 part 3: sharded certification jobs" && git push
```
The push (paths filter: only these folders and this workflow) starts one `launch` job, which dispatches one run per
item. Manual start: Actions → round2c-certificates → Run workflow (item = all, or one ID). Every job is ≤ 20 min
(`timeout-minutes: 20`; ~8–14 min of work). Branch-and-bound items run one round per workflow run (≤ 256 shards each)
and the round's merge job dispatches the next round (≤ 4 rounds) with the previous run id; state travels as an
artifact. Long FDTD runs are chains of jobs with checkpoints in `actions/cache` (keys carry the run id; the previous
link's entry is deleted after the next is saved). The workflow needs `actions: write` (already in the file).

## Jobs
| ID | jobs per run | rigour | acceptance | local smoke test |
|---|---|---|---|---|
| 005 (s = 21/20 rows) | plan + ≤256 arc shards + merge, ≤4 rounds | interval (verified fp) | both contours: arcs chain exactly 0→1 on all edges, one shared eigen-congruence, winding decided, count = 4 | hard arc stops cleanly at its deadline (s 0.5625→0.56560 in 80 s), easy arc complete in 31 s, re-plan/final logic OK |
| 056 | plan + ≤256 leaf shards + merge/replay, ≤4 rounds | exact | Group-I replay + no-LP replay of all new certificates; bound ≤ Group I | worst leaf 0.2217224→0.2084961; global 22.172241→22.172213 %, replay OK |
| 051 | 6 resolutions × 8 chained links + table | numerical evidence, not a proof | part-1 `verify.py run/table` | chunked = unchunked (mock meep); real Meep checkpointing not testable here |
| 156 | 124 shards (n = 512…8192) + 5 merges + intersection | exact | every subinterval once; enclosure no wider than n = 64 | n = 512, 4096 shards 1 s each; intersection logic |
| 103 | 80 single jobs + 4 chains (Δx = 0.025) + table | numerical evidence, not a proof | all reference runs incl. Δx = 0.025 present; energy ledger < 1e-9 | grids exactly as printed; ratios Δx .25: Ey .7546 Ez .8864 (book .7876/.8887); ledger 3e-14 |
| 334 | 16 shards + merge | exact | best certified B > round 1 (0.399086 eV) | (a, m) = (3 nm, 1.5): 0.4379 eV |
| 408 | plan + ≤256 box shards + merge, ≤4 rounds | interval (archive conventions) | exact tiling of the geometry box, every leaf bound > 0 (min printed) | whole box: ≥ 4.4006 W (tight), ≥ 4.3536 W (wide) |
| 451 | 6 rows + summary | interval (libm ≤ 16 ulp) | validated tube closes; all lines taut on every step box over 1500 s | Hs 6/1.0 MN on 60 s: closed |e_q| ≤ 1.55e-4 m, min tension ≥ 63 526 N; Hs 10/1.5 MN on 20 s: ≥ 802 106 N |
| 470 | 32 shards + 2 merges | interval (exp 4 ulp) | complete panels; enclosures printed | net 819.691–819.709 W (R7: 819.70), 817.662–817.680 W (R3: 817.67), 1-yr bound ≤ 0.3203 % |
| 036 | none | — | — | skipped: material missing (search recorded in round2/036/README.md) |

Each folder has a README (what is certified, label, runtime, acceptance, output).
