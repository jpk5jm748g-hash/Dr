# Round 2e (workflow round2e.yml): 005dr, A24s, 441g
All jobs: timeout 20 min, internal deadline ≤ 14.5 min with partial results saved, verify step in every job.
* 005dr — directed-rounding replay of the Q30 winding runs, all four contours, chained rounds (≤ 6); see 005/sharded/README.md.
* A24s — 16 timed-out pieces split ×4, relaxed merge rule; see A24/README.md.
* 441g — point-certificate grid at 0.1 K; band certificate not available, see 441/iv/README.md.
Launch: push (only changed items are dispatched) or workflow_dispatch with item = all | 005dr | A24s | 441g.
