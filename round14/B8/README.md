# round14/B8: delay margin of the GaN buck type-III loop, lower bound beyond 5.65 us

Same certificate program and parameter box as round9/B8 (see round9/B8/README.md). New delays 5.655, 5.66, 5.663 us
(rigorous upper bound from an imaginary-axis root at the corner L=17.6 uH, C=176 uF, r=2 mOhm, RL=0, g=0, Vin=52 V:
tau_c in [5.6660463, 5.6660490] us, exact rational certificate). Omega slices refined in [1e5, 2.5e5] rad/s,
where the cells concentrate (crossing frequency 1.5846e5 rad/s). 79 slices x 3 delays = 237 shards,
timeout-minutes 20, internal deadline 840 s per shard. PASS for a delay iff every slice is complete with zero failed
cells and the tail checks pass. Output: artifact b8-verify (verify.txt).
