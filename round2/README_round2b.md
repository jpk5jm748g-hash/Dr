# Round-2 certifications, part 2 (items skipped in part 1)

Workflow: `.github/workflows/round2b.yml` (name `round2b-certificates`). It is triggered by `workflow_dispatch` and
by a push to `round2-certs` that touches `round2/179/**` or the workflow file. The `paths:` filter means a push of
part 2 does not re-run part 1. Each job has `timeout-minutes: 20` and is designed to take about 2–5 min on a
2-core runner.

## How to push
```
cd Dr && git checkout round2-certs          # the branch from part 1
cp -r /path/to/round2b/.github /path/to/round2b/round2 .   # adds round2b.yml, round2/179, round2/117, this file
git add .github/workflows/round2b.yml round2/179 round2/117 round2/README_round2b.md
git commit -m "Round-2 part 2: 179 certificate workflow"
git push
```
To start it by hand: GitHub → Actions → `round2b-certificates` → Run workflow (branch `round2-certs`), or
`gh workflow run round2b.yml --ref round2-certs`.

## Jobs
| ID | jobs | rigour | acceptance | local smoke test |
|---|---|---|---|---|
| 179 | `c179` × 16 shards (12 base segments each) + `m179` merge | interval (outward rounding, a priori dgemm bounds, integer-ball transcendentals) + exact rational acceptance | every cell: max(d_i, d_{i+1}) + (h/m)²/8 · 3√(2n) Λ_n < tol_{j,n}; all 192 segments; archived polygon winding = 2 | see `179/README.md` |

Artifacts: `cert-179-<shard>` (result json, tol/build/cert logs) and `cert-179-merge` (verdict). A red job means
"not certified", never a weakened claim.

## Items not included, and why
- **117** (2-D interval quadrature): code is in `round2/117` but not in the workflow. The integrand is checked
  against the archive formulas, and the tail certificate is extended to cut off at q·d > 4. The order-0 adaptive
  quadrature does not finish: near the InAs light line, narrow guided-mode resonances need boxes of about
  10⁻⁶ in size, and a slab of 0.36/4096 eV did not finish in 300 s. A first-order (Taylor-model) integrator is
  needed. Details are in `117/README.md`.
- **032** (enumeration over 10-multisets of the 108 types): not written. Each multiset needs the exact minimum
  makespan T*(σ) of a 60-task schedule. The constraints are: three devices, bus transfers with setup times, the
  per-device dynamic power caps and the 102-W facility envelope, and memory. The archive has only heuristic
  schedulers (`anneal.cpp`, `disjunctive_search.cpp`); a single exact T* at T = 75/76 was already the R09
  bottleneck. There are about 10¹³ multisets, and no dominance or pruning argument in the material cuts this to
  something finite in practice. The algorithm cannot be written from the available material without a new exact
  scheduling method.
- **A24** (connectedness inside the window): not written. The algorithm is clear: enclose the frozen 52-rail
  core S(f) over f-intervals by interval network solves, cascade with the 12-cavity front over the whole 37-variable
  box, then prove |S21|² strictly monotone on both transition bands and ≥ ½ in between. But this needs
  `r15_sparse_hybrid`, `r15_coax_tem`, `r16_joint_vendor_copper_certificate` and `r15_bandwidth_retune`
  re-implemented in interval arithmetic with f-derivatives, and validated. This was not done in this round.
- **A26** (bounds (255)): not written. It needs the interval Floquet resolvent with infinite-tail and derivative
  enclosures (the machinery of Theorem 67), extended to ∂S over 15 variables. This was not done in this round.
- **036, 103**: a fresh search (the a179/a117/aA24/aA26/a032 archives, /home/claude/push*, all 39 branches of the
  Dr clone, miracle-solver) again found no soliton state or doubled 40-mode operator (036), and no
  bus/ring/gap/sponge geometry for the four-geometry fibre (103). The only Kerr file is a generic 2-D Meep
  ring benchmark (`kerr-r11-linear-benchmark.yml`), not the device.
