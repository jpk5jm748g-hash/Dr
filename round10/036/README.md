# round10/036 — open TM reference transmission interval (Kerr microcomb R18, Thm 26.3, Table 17)

Model: R18 Section 26.3 exactly (Omega=(-4,4)^2 um, staircase ring radii 1.25-1.75 and bus [-2.5,-2], eps'=4/1,
eps''=1/10, k=4, impedance boundary, smooth quartic port input). `herm.py` is the R18 archive script
code/r11_open_tm_hermite.py with three changes: output root from env HROOT, an internal deadline (DEADLINE_S),
and the stage-10 absorption-norm trace bound ||e||_dOmega <= (R3+sqrt(R3^2+2.5 R2^2))/8 (valid since R1=0).
SciPy only proposes coefficients; residuals of the rounded witness are exact rationals.
Shards: n=40,48,56,64 (one job each, about 3-12 min). Local results: n=24 replay and fresh n=32
(95 s): T in [0.0589403, 0.1104154] at h=1/32. verify.py rechecks the interval arithmetic and prints the tightest interval.
Install: copy folder to round10/036/, workflow.yml to .github/workflows/round10-036.yml; push to round2-certs.

Stage-11 fix: the n=64 job of the first run was stopped by the runner (memory; SuperLU with the default COLAMD
order). The proposal solve now uses a nested-dissection node order with unpivoted LU of the Hermitian positive definite
normal matrix (SOLVER=nd, default; SOLVER=spsolve restores the old call). Peak memory measured locally: n=16 0.59 GB
(was 1.1 GB), n=32 2.4 GB. The exact residual verification is unchanged.
