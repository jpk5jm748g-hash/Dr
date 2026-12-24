# 051 (sharded) — Meep resolution study as chains of short jobs

**Label: NUMERICAL EVIDENCE, NOT A PROOF** (unchanged; see part-1 README and Lemma G051).

**What is new.** Part 1 ran each resolution in one ≤ 30-min job, which cannot finish at resolution ≥ 56. Here each
resolution (24, 32, 44, 56, 64, 80) is its own chain of ≤ 20-min jobs: `fdtd051c.py` runs the unchanged benchmark
(geometry, source, monitors, PML .85, clearance .55, 85 time units after the source) under MPI (4 ranks) until its
wall-clock budget, then dumps the time-domain fields (`sim.dump`) and each flux monitor's accumulated DFT data
(`get_flux_data`, one pickle per rank); the next job of the chain rebuilds the same simulation, loads both, checks
that the restored Meep time equals the saved one (otherwise it stops with an error rather than continue from a wrong
state) and goes on. Checkpoints travel between the jobs through `actions/cache` (keys carry the run id).

**Acceptance.** As part 1: `verify.py run` per resolution (finished, positive fluxes, shell mismatch < 8 %),
`verify.py table` for the convergence table (observed order, Richardson at f = 1; needs a resolution ≥ 44).

**Local smoke test.** Against a mock `meep` module (Meep cannot be installed here): a run split into 3 chunks gives
bit-identical fluxes to the same run in one chunk (logic of dump/load/flux restore and of the collective stop).
The real Meep checkpoint path is NOT tested locally.

**Round 2e: pinned install.** Every link now installs Meep with micromamba 2.0.5 and explicit versions
(python 3.11, pymeep 1.35.1 mpi_mpich build, mpich, mpi4py, numpy; conda-forge only), checks `import meep, mpi4py`
and retries the environment up to 3 times; the run uses `micromamba run -n meep mpirun -np 4`. Link budget 780 s
(20-min jobs). Results of run 51433711102: resolutions 24-64 finished; 80 remains.
