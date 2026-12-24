# 465: kernel replay of the R7-R9 Lean/Coq leaves (manuscript pp. 9790, 9800)
Files: research/ams-r{7,8,9}/R{7,8,9}.{v,lean} in the Dr repository (18 lemmas per language).
Setup: copy SHA256SUMS to P3_gha_465/SHA256SUMS in the Dr repository root, and workflow.yml to .github/workflows/.
Run: workflow_dispatch. Two independent jobs (coq, lean), each <=10 min (apt coq ~1-2 min; Lean uses the Mathlib prebuilt cache).
Pass: both jobs green; download the logs and run `python3 verify.py coq.log lean.log` -> PASS.
Paper proofs of all 18 statements are in the P3 block for 465; this job is only the mechanical kernel check.
