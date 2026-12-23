#!/usr/bin/env python3
"""A24: exact check that Re(LIN) (the conductance part of the core nodal matrix, binary64 entries) is symmetric positive
definite, by exact rational LDL^T (fractions).  With Re z_j(f) >= 0 for every branch (parallel/series combinations of
R >= 0, K sqrt f >= 0, and lossy TEM stubs), the frozen core is a passive two-port, as Theorem I.A24 requires."""
import json, sys
from fractions import Fraction as F
d = json.load(open(sys.argv[1]))
A = [[F(float.fromhex(x)) for x in r] for r in d['LIN_re']]
n = len(A)
assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n)), 'not symmetric'
for k in range(n):
    p = A[k][k]
    assert p > 0, ('nonpositive pivot', k)
    for i in range(k + 1, n):
        if A[i][k]:
            m = A[i][k] / p
            for j in range(k + 1, n): A[i][j] -= m * A[k][j]
print('Re(LIN) is symmetric positive definite (exact, %d pivots > 0)' % n)
