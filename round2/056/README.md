# 056 — RTD maximum efficiency: stronger R7 weighted-traversal relaxation

**What is certified.** An exact upper bound on sup η_port for the archived stitched-spline reduced family
(V_s ∈ [0.20, 0.24] V, G_r ∈ [0.5, 20] mS, support [0.13, 0.32] V, f ≥ 100 GHz). Start: the Group-I bound
22.172241158 % (331 leaves, 540 replayed certificates). Lower bound unchanged (R12 witness 15.10862 %).

**What is new.** Two knobs of the author's R7 dual, both admissible by the R7 theorem (any bounded nonnegative
piecewise-constant H supported in [0.16, 0.25] V):
- `NBINS`: each R7 bin is split into NBINS/4 equal rational sub-bins (NBINS = 4 reproduces R7 exactly);
- `R7STEPS`: number of LP profile-generation rounds (R7 used 12).
Local finding (float LP, worst leaf): the "saturation at 22.172 %" reported in Group I is an artifact of the
12-round cap. With 4 bins and 40 rounds the exact-verified leaf bound drops from 0.2217224 to 0.2084961
(four leaves done locally, replay OK). The global bound then moves to the next-worst leaves; this job processes
them worst-first (reweight each leaf once, then split).

**Rigour label: exact.** LP (HiGHS) only proposes multipliers; acceptance is by the author's exact tensor-Bernstein
verifier (integer floor/ceil at scale 1e15, exact Fraction dot products). Coverage and inheritance as in R8/Group I.

**Runtime.** About 10 s per leaf reweight at (4 bins, 40 rounds); each matrix entry runs up to its deadline
(20 min) and saves after every step, then replays.

**Acceptance (`verify.py`).** (1) `NBINS=4 python3 rtd/i_refine.py --replay` re-verifies the Group-I start state;
(2) `i_bins.py --replay` re-verifies every new certificate with no LP; (3) exit 0 iff the new exact bound is ≤ the
Group-I bound. The bound printed by the replay is the certified result.

**Output.** `cert-056-<nb>-<steps>/data/i_bins<nb>.json` (all weights/profiles) and `i_bins<nb>_replay.json`.
