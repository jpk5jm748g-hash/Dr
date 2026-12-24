# 059: exact check of the chain inequality S(6) at every vertex of P_E(6)

s059.c enumerates every homomorphism h: Q_6 -> Z (|h(x)-h(x+e_i)| = 1) with h(0) = min h = 0, one representative of each
orbit of the cell-flip group (R_h is flip-invariant because m_j -> +-m_j), and checks that
R_h(1+t) = t^2 Z^2 - (t+2)^2 N_6^2 - 4(1+t) sum_{j<6} N_j^2 has only nonnegative integer coefficients (exact int64).
Sanity: with -DK=3,4,5 and without -DMINZERO it reproduces the vertex counts 38, 990, 395094 (zero negatives).
Sharding: 4 jobs, by the residue of the DFS prefix index at depth 24; about 9-12 min each (internal deadline 15 min). verify.py sums the shard logs.
