# Mathematics R3 — numerical shards for the open studies

Code for the computations that accompany *Invariants, Reduction and Reconstruction*
(Mathematics R3). Every job is sized for a single Actions runner within the workflow
timeout; large searches are split into independent shards, and the shards together
cover the whole search space.

| file | study | what it decides |
|---|---|---|
| `collatz_cycles.c` | 14 | exhausts every exponent vector of a cycle with `k` odd terms; a shard takes the first exponents congruent to its index mod 16 |
| `torus_capacity.py` | 26 | exact maximum number of points of `D_K` on a central hyperplane of a given normal height |
| `torus_cover.c` | 26 | local search for a short cover of `D_K` (needs `sets.bin`, built from the capacity output) |
| `su2_gap.c` | 72 | SU(2) Wilson action, pseudo-heatbath, plaquette and Creutz ratios at one `beta` |
| `hadamard2676.c` | 34 | annealing search for four ±1 circulant sequences of length 669 with vanishing autocorrelation sum |

## What is already settled here

* Study 14: no cycle of the accelerated odd map has 21 or fewer odd terms
  (17 279 066 515 exponent vectors, exact 128-bit arithmetic). The window
  `k log2 3 < S <= k log2(10/3)` that makes the search finite is proved in the
  supplement. The workflow continues at `k = 22`.
* Study 26, `K = 5`: the exact capacity by normal height is
  577, 289, 195, 161, 161, 99, 85, 84, 67, 84, 56, 56 for heights 1 to 12.
  The covering relaxation over those 177 712 hyperplanes has value 27.1202, so a cover
  whose normals have height at most 12 needs at least 28 of them. The workflow extends
  the capacity table to heights 13 to 24, which is what an unrestricted lower bound needs.
* Study 72: on `8^4`, the plaquette at `beta = 1` is 0.243 against the strong-coupling
  value `beta/4 = 0.25`, which checks the code; Creutz ratios fall from 1.17 to 0.17
  between `beta = 1.0` and `2.7`.
* Study 34: the admissible row sums are the 43 quadruples of odd integers with
  `a^2+b^2+c^2+d^2 = 2676`; no congruence obstruction exists, so only a construction is
  missing. The workflow searches for one.

Each job writes an `evidence/` directory with the log, a provenance line holding the
commit and run id, and `SHA256SUMS.txt`.
