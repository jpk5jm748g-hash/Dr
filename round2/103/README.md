# 103 — bus + ring Yee benchmark at the required resolution (NUMERICAL EVIDENCE, NOT A PROOF)

**Material search (recorded).** The part-1 package skipped 103 because "the script and geometry are in neither the
archives nor the GitHub clones". A new search found the full specification printed in the book itself (four-geometry
fibre paper, Sec. 53 "Full-vector spatial discretization with a provable energy ledger" and Sec. 53.1, Table 15;
book text dump /home/claude/w/p2.txt, around line 94460): scheme (179)–(180), n = 1.46, ring R = 2.5, r_c = 0.48,
gap 0.25, bus centre y_b = −R − 2r_c − g, box ≈ 10 × 12 × 5 (40×48×20 at Δx 0.25, 50×60×26 at Δx 0.20),
staggered-edge material sampling, Δt = 0.5Δx, T = 65, λ = 1.55, envelope sd 4 / centre 16, current Ey or Ez at
x = −3.5 in the bus, 1-µm cubic conductivity ramp on all six sides of a periodic box, observable ∫∫|E|² on a disk of
radius 0.85 near x = 3.5. Searched without success for the author's script: /home/claude/arch, /home/claude/push*,
all 128 commits of every branch of jpk5jm748g-hash/Dr (fresh mirror clone), /home/claude/jpk5jm748g-hash/*.

**Program.** `fdtd103.c` implements exactly (179)–(180) (OpenMP; double, or single with -DSINGLE; checkpoint/resume).
Two quantities are not printed and are our choices, recorded in every output and varied in the job:
the source's spatial sd (0.24 µm reference; 0.12) and the sponge peak (24 reference; 6).
With LEDGER = 1 it checks the exact discrete energy identity (181) every step.

**Reproduction check (local).** Grids come out exactly as printed (40×48×20, 50×60×26). Ratios (ring / straight)
at the reference choices: Δx 0.25: Ey 0.7546, Ez 0.8864 (book 0.787552, 0.888663); Δx 0.20: Ey 0.8108, Ez 0.8578
(book 0.844151, 0.882156); with sd 0.12, sponge 6: 0.7828 / 0.8939 / 0.8263 / 0.8726. The energy ledger (181)
closes to 3–4e-14 of the source work (book: 1.461e-15 accumulated). So the reconstruction matches the printed
setup closely but not digit-for-digit (the unprinted parameters matter at these coarse meshes).

**Job.** Δx ∈ {0.25, 0.2, 0.1, 0.05, 0.035} × ring/no ring × Ey/Ez × 4 parameter choices (80 jobs, one each), and
Δx = 0.025 (the round-1 requirement: < 0.1 rad axial round-trip phase error) × ring/no ring × Ey/Ez at the reference
choice as checkpointed chains (≈ 38 M cells, 5200 steps, single precision, `actions/cache` between links).
`table103.py` prints the ratio table by mesh, the successive differences, the spread over the unprinted parameters,
and exits 0 iff all reference runs exist (incl. Δx = 0.025) and every ledger check (where enabled) is < 1e-9.

**What it can show.** Convergence (or not) of the printed diagnostic under refinement and its sensitivity to the
unprinted choices. It cannot give a continuum error bound (sponge is not an exact outgoing condition; no a
posteriori estimator) — label NUMERICAL EVIDENCE, NOT A PROOF.
