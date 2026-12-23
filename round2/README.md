# Round-2 long certifications for GitHub Actions (Part 11)

Ready-to-push package for `jpk5jm748g-hash/Dr`. One workflow (`.github/workflows/round2.yml`), one folder per item
(`round2/<ID>/`, each with its own README: what is certified, rigour label, runtime, acceptance, how to read output).

## How to push
```
git clone https://github.com/jpk5jm748g-hash/Dr && cd Dr
git checkout -b round2-certs
unzip /path/to/Dr_round2_actions.zip   # creates .github/workflows/round2.yml and round2/ (this file is round2/README.md)
git add .github/workflows/round2.yml round2
git commit -m "Round-2 certification workflow"
git push -u origin round2-certs
```
The push to `round2-certs` starts the workflow. To start it again by hand: GitHub → Actions → "round2-certificates"
→ "Run workflow" → branch `round2-certs` (or `gh workflow run round2.yml --ref round2-certs`).
Results: each job uploads an artifact `cert-<ID>-...`; merge jobs (`m054`, `m156`, `m005`, `m051`) print the final
verdict. A red job means "not certified" (or not finished), never a weakened claim.

## Jobs
| ID | jobs | rigour | what decides acceptance | local smoke test |
|---|---|---|---|---|
| 054 | 3 T × 32 f-shards + 3 merges | interval (binary64, 1-ulp outward per op) | all 32 shards certified, f-intervals abut and span [1,6] GHz | 1 mW shard 11/16 certified in 8 s; 1.05 mW shard 5/16 certified in 52 s; merge tested |
| 156 | 3 n (128/256/512) × 8 shards + 3 merges | exact rational | all n subintervals present, enclosure not wider than n = 64 | full n = 128 run: (0,0) entry ∈ [1.2962676255e-9, 1.3005776686e-9] m³ (half the n = 64 width) |
| 138 | 5 (bb138m with gcc and clang; bb138 at 0.31/0.313/0.314) | interval + libm assumption (erfc/exp slack 1e-13) | log says CERTIFIED and J* enclosure inside the manuscript interval | full bb138m re-run: CERTIFIED, J* ∈ [0.314348881928526, 0.314348881929086] (31 s) |
| 005 | 2 s × 2 radii × 4 edges × 2 halves + 4 merges | verified floating point (a priori bounds) | contour complete, winding decided, count = 4 | one shard (s = 1, Ω_.01, edge 0, s ∈ [0, 0.05]) in 86 s; merge tested on synthetic shards |
| 441 | 5 temperatures (149, 149.5, 150, 150.5, 151 K) | interval (50-digit Decimal) | both C-sign certificates pass; enclosure ordered | full T = 149 K run: max core \|E\| ∈ [374613.476, 374613.749] V/m (59 s) |
| 056 | 4 (bins, LP rounds) = (4,40), (4,80), (8,60), (16,80) | exact (Bernstein verifier) | Group-I replay + no-LP replay of all new certificates; bound ≤ 22.172241158 % | 4 leaves at (4,40): leaf bound 0.22172 → 0.20850, replay OK |
| 051 | 5 resolutions (24–64) + table | numerical evidence, not a proof | run finished, shells positive, mismatch < 8 % | logic only, against a mock meep module |

Compiler flags for the C certificates: `-O3 -march=native -ffp-contract=off` (no FMA contraction behind the outward
widening).

## Items not included, and why
- **179** (outward-rounded analytic comparison): not written. It needs a rigorous enclosure of the FFT Gram data
  T_r, L_r (400,630 radii) built by the author's floating pipeline (no interval FFT is available, and no established
  error bound for scipy's FFT), rigorous sup bounds of c_r'', l_r'' per segment, and — because the archived 192-point
  polygon is fixed and the Taylor majorant fails there for ranks 4–8 (ratios 3.7–5) — a new subdivided comparison
  scheme. None of this exists in the material.
- **032** (exhaustive enumeration): not written. There are C(117,10) ≈ 8.9e13 multisets of the 108 types, and each
  needs a minimum-makespan feasibility solve of the 60-task schedule (the hard core). The material has only the
  author's heuristic `build`; there is no exact scheduling oracle and no pruning scheme to make this finite in practice.
- **A24** (connectedness inside the window): not written. It needs an interval enclosure of the 52-rail core
  core_s(f) (a floating SPICE-type solve) and a 38-D branch-and-bound.
- **A26** (±0.1° carrier certificate): not written. It needs the interval Floquet resolvent with infinite-tail and
  derivative enclosures for bounds (255).
- **036** (validated argument principle, |z| ≤ 140.005): material missing — the computed soliton state and the
  doubled 40-mode operator are not in the archives.
- **103** (FDTD at the required resolution): material missing — the script and geometry (bus, ring, gap, the four
  geometries, sponge) are in neither the archives nor the GitHub clones.
- **117** (2-D interval quadrature): not written. Below the gap the lossless InAs layer between the Au mirror and the
  vacuum gap carries sharp guided-mode resonances, so the integrator must be adaptive and interval-valid through
  them. I did not write and validate one here.

## Findings made while building the package
- **005:** the round-2 text says all four Q30 rows are certified, but the local logs back only s = 1. The
  s = 21/20, Ω_.01 run ended with an AssertionError (step underflow on edge 2), and the Ω_.014 log is truncated. The
  `c005` jobs re-run all four.
- **056:** the round-2 saturation at 22.172 % comes from the 12-round cap on LP profile generation, not from the
  relaxation. With 40 rounds the worst leaf certifies at 20.85 %.
