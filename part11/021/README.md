# TFHE R7-R9 concrete lattice-attack estimates (item 021-N1)

The manuscript (book pp. 15654, 15665, 15672, 15683) states that dual, hybrid, BKW and structural
attack costs of its selected parameters were never estimated with the Lattice Estimator.
This job runs the upstream estimator (malb/lattice-estimator, commit recorded in commit.txt)
inside the official SageMath 10.6 container, one (instance, attack) pair per job:
28 shards, each capped at 9 minutes (job timeout 10 minutes), at most 4 in parallel.

Instances (binary secret, error = discrete Gaussian of width 8, i.e. sd = 8/sqrt(2 pi)):
  lwe_init    n=4096,  q=2^45, m=6838
  lwe_switch  n=4096,  q=2^45, m=32768
  rlwe_flat   n=32768, q=2^45, m=16384 (ring structure ignored; heuristic)
  lwe_r9_q16  n=4096,  q=2^16, m=32768

Verify: the `collect` job prints, per instance, the smallest log2(rop) over all attacks and flags
any value below 128.  Outputs are heuristic cost-model estimates, not lower bounds on attack cost
and not a proof of security; ring-specific, multi-target and side-channel costs are not covered.
Copy this folder to the root of the Dr repository (keeping .github/workflows) and dispatch
`tfhe-lattice-estimates`.
