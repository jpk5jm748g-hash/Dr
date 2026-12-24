# 465 (stage 10): kernel replay of all formal leaves of AMS R12

Book items: p. 9786-9800 (R7-R9 Lean/Coq leaves not kernel-checked) and the R10-R12 leaves that the
R12 status declares "supplied source-only" (seven SMT, seven Lean, seven Coq leaves).
Source: Google Drive "AMS_FORMAL_VERIFICATION_R12_SLIM.zip" (id 1q50-Grod2qEe0YVsgH35zYZcDOJFZOgz),
folder AMS_R12/formal, copied byte-for-byte into src/ (SHA256SUMS). R7-R9 are byte-identical to the
stage-9 spec (M4_gha/465), which this job supersedes (it adds R10, R11, R12, Certificates, Prefix and
the 11 SMT files: 256 check-sat leaves in total).
Install: copy this folder to round10/465/ and workflow.yml to .github/workflows/round10-465.yml on
branch round2-certs; the push triggers it (or workflow_dispatch).
Jobs (each timeout-minutes 20, internal deadline <= 15 min, logs uploaded on any exit):
  coq  - apt coq, compile Certificates, R7..R12, Print Assumptions of every lemma (~3-5 min)
  lean - elan + Mathlib v4.19.0 prebuilt cache, every .lean file, #print axioms per theorem (~8-12 min)
  smt  - pip z3-solver 4.13.4.0, every check-sat must answer unsat (negated claims) (~1 min)
  verify - PASS iff all files compile, no sorry/Admitted, only standard axioms, all SMT answers unsat.
Pass: artifact "cert-465-r10" contains PASS.
Local test: axioms.py and verify.py were run on synthetic logs (PASS case and a sorryAx FAIL case);
coqc, lean and z3 are not installed locally.
