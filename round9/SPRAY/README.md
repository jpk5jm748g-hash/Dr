# round9/SPRAY — completion of the R10 split-compression ledger run (manuscript p. 4791)

**Manuscript item.** p. 4791: run 49071542335 (miracle-solver, branch `solver/axis-flux-public-20261213`,
workflow `axis-flux-public.yml`) "has not yet supplied a completed output at this cutoff".
GitHub record: the job installed and instrumented Basilisk, then the single step running all four cases
sequentially was **cancelled at its 15-min job timeout** (started 05:29:40Z, cancelled 05:44:55Z, 2026-12-13);
no case output was produced. No other branch of Dr or miracle-solver, nor /home/claude/arch, holds its output.

**What this job does.** Exactly the author's R10 computation (same pinned Basilisk commit
7a7dba1c4e82f3c982f87b958d3855b0659a4bf6, same `vof.h` instrumentation `patch_vof.py`, same `audit.c`,
same arguments), but one case per job:
L8 tol 1e-8 / 1e-10 / 1e-12 (L = 0.5), and L9 two-wave tol 1e-10 (L = 1).
It is the manuscript's own generic dimensionless benchmark (density ratio 10), not the water–air nozzle;
results are diagnostics of the split-flux/regrid ledger, not a topology certificate.

**Limits.** timeout-minutes 20 per job; the solver runs under `timeout 900` (15 min) with output streamed to
`results/<case>.txt`, so a partial trajectory is always saved and uploaded. The L9 case may stop before
t = 0.075; verify reports PARTIAL with the last time reached.

**Acceptance (`verify.py`).** For each case: last time reached, final relative volume error, maximum
exact-ledger defect |v − v0 − regrid − between − pending|/v0 (must be ≤ 1e-9), and maximum per-step
split-flux residual `maxstepres`. Exit 0 iff every present case has output and passes the ledger test.

**Local test.** verify.py was tested on a synthetic two-line output; the solver itself needs the pinned
upstream source and runs only on the runner.

Files: `workflow.yml` (install as `.github/workflows/round9-spray.yml`), `patch_vof.py`, `audit.c`, `verify.py`.
