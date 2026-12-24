# 109: exact rank certificate for depth N+1, N = 41..100

For each N, the Jacobian of Phi(d_1..d_{N+1}) = D_{N+1} W ... D_1 W (W with entries w^{jk}, w of order N in F_q,
q the least prime = 1 mod N above 10^6) is evaluated at pseudo-random masks (numpy default_rng(1)), the N-1 gauge columns
(entry 0 of masks 1..N) are removed, and the resulting N^2 x N^2 matrix is factored by blocked LU modulo q.
All matrix products are exact: float64 matmuls with inner dimension chunked so that every partial sum is below 2^52.
A nonzero determinant modulo q gives a nonzero N^2 x N^2 minor over Z[omega], hence complex rank N^2 (round-5 argument).
Shards: the 60 values of N are packed into jobs of about 10 min of estimated work (cost ~ N^6); internal deadline 15 min, job timeout 20 min; results are saved after every N.
verify.py collects all shards, checks the field data, and (with --cross) recomputes N = 41 with plain elimination.
