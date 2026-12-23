# Round-2 certifications, part 4 (117, A24, A26, 032)
Workflow `.github/workflows/round2d.yml` (`round2d-certificates`): push to `round2-certs` touching these folders (or
`gh workflow run round2d.yml --ref round2-certs -f item=all`) starts one run per item; 117 and 032 chain further rounds.
Every job ≤ 20 min (≈ 9 min of work), ≤ 256 jobs per run. Copy `.github/` and `round2/` into the Dr checkout, commit, push.
| ID | jobs | rigour | local smoke |
|---|---|---|---|
| 117 | 256 × (16 pieces), ≤ 4 rounds | interval + libm (first-order mean-value quadrature) | gradient/FD check; pipeline OK |
| A26 | 256 f-ranges | interval, verified solve, infinite tail | shard 0 certified (0.7150 < 0.8384) |
| A24 | 256 × 4 window pieces | interval, Theorem-55 resolvent + verified 52×52 core | core check; dip pieces certified |
| 032 | 256 prefix/open shards, ≤ 8 rounds | exact integer + author's verify | runs; leaves mostly OPEN (see README) |
