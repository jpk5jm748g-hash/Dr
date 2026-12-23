# 051 — Meep resolution study of the archived open-flux benchmark (resolutions 24, 32, 44, 56, 64)

**Label: NUMERICAL EVIDENCE, NOT A PROOF.** Nothing here certifies field or radiation-Q convergence. Lemma G051
(round 1) shows that shell flux conservation cannot bound the flux error, and a real certificate needs an
a posteriori residual estimator for the open (PML) problem.

**What is run.** The author's executed benchmark `a051/QCL_R12/logs/r12/github/open_flux/open_flux.py`
(dielectric block 0.5 × 1.25 × 0.25, n = 3, PEC plates of thickness 0.125, Ez Gaussian source f0 = 1, fwidth 0.6,
two flux boxes at gaps 0.13 and 0.27, 5 frequencies in [0.85, 1.15]). Geometry, source and monitors are unchanged;
the configuration is the author's largest one (PML 0.85, clearance 0.55, run 85 after sources); only the
resolution varies. The archived runs used resolutions 12 and 18; Proposition 051-J1 shows that ≥ 44 is needed for
a 1 % axial Yee dispersion error at f = 1.15 in n = 3.

**Runtime.** Unknown here (Meep cannot be installed in the build environment). Estimate: resolution 64 is about
11.5 M cells × ~13,000 steps on one core, 1–3 h.

**Acceptance.** `verify.py run`: the run finished, both shells have positive flux and the shell mismatch is
< 8 % (the author's own assertion). `verify.py table`: prints the inner-shell flux by resolution, the observed order
and a Richardson extrapolation at f = 1 (exit 0 if a resolution ≥ 44 is present). These numbers are evidence only.

**Local test.** The wrapper and the table logic were run against a mock `meep` module (synthetic fluxes with a
known 1/res² error; the table recovered order 2.000). The real Meep run was not executed locally.
