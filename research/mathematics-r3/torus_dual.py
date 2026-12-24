"""Study 26: a rigorous lower bound for the covering number via an exact dual certificate.

Reads sets.bin (written by torus_sets.py), solves the fractional packing LP

    maximise  sum_x y_x    subject to   sum_{x in S} y_x <= 1 for every hyperplane S,
                                        y >= 0,

then converts the floating point optimiser output into an EXACT rational certificate:
every y_x is replaced by an integer numerator over a common integer denominator T,
feasibility is verified in integer arithmetic against all NS hyperplanes, and the
resulting value is a proved lower bound for the fractional, hence the integral,
covering number.  Nothing in the final bound depends on the solver being correct.

usage: python3 torus_dual.py sets.bin [SCALE]
"""
import sys, struct
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

path = sys.argv[1]
SCALE = int(sys.argv[2]) if len(sys.argv) > 2 else 10**7
HSOLVE = int(sys.argv[3]) if len(sys.argv) > 3 else 6   # solve on these heights, verify on all

with open(path, 'rb') as f:
    NP, NS = struct.unpack('<ii', f.read(8))
    hts = np.frombuffer(f.read(4 * NS), dtype='<i4').copy()
    np.frombuffer(f.read(4 * NS), dtype='<i4')          # capacities, unused here
    W = (NP + 63) // 64
    bits = np.frombuffer(f.read(8 * NS * W), dtype='<u8').reshape(NS, W)
print('NP', NP, 'NS', NS, flush=True)

rows, cols = [], []
step = 20000
for s in range(0, NS, step):
    blk = np.unpackbits(bits[s:s + step].view(np.uint8), axis=1, bitorder='little')[:, :NP]
    r, c = np.nonzero(blk)
    rows.append(r + s); cols.append(c)
rows = np.concatenate(rows); cols = np.concatenate(cols)
A = coo_matrix((np.ones(len(rows), np.int8), (rows, cols)), shape=(NS, NP)).tocsr()
print('nnz', A.nnz, flush=True)

# row generation: start from the low heights, then add violated rows until none remain
sub = np.nonzero(hts <= HSOLVE)[0]
print('starting on', len(sub), 'of', NS, 'hyperplanes (height <=', HSOLVE, ')', flush=True)
for rnd in range(40):
    As = A[sub]
    res = linprog(-np.ones(NP), A_ub=As, b_ub=np.ones(len(sub)), bounds=(0, None), method='highs')
    load = A.dot(np.maximum(res.x, 0.0))
    viol = np.nonzero(load > 1 + 1e-9)[0]
    print('round', rnd, 'rows', len(sub), 'lp', -res.fun, 'violated', len(viol),
          'max load', float(load.max()), flush=True)
    if len(viol) == 0:
        break
    order = viol[np.argsort(-load[viol])][:20000]
    sub = np.union1d(sub, order)
print('status', res.status, 'lp value', -res.fun, flush=True)

# ---- exact certificate -------------------------------------------------
y = np.maximum(res.x, 0.0)
num = np.floor(y * SCALE).astype(object)                # integer numerators
numi = np.array([int(v) for v in num], dtype=np.int64)
load = A.dot(numi)                                      # integer load of each hyperplane
T = int(load.max())                                     # common denominator
S = int(numi.sum())
assert T > 0
from fractions import Fraction
val = Fraction(S, T)
bound = -((-S) // T)                                    # ceil(S/T)
print('denominator T', T, 'numerator sum', S)
print('certified fractional cover >=', float(val), '=', val)
print('CERTIFIED LOWER BOUND  J >=', bound)
# re-verify feasibility in pure integer arithmetic
assert int(A.dot(numi).max()) <= T, 'certificate infeasible'
print('feasibility verified exactly over all', NS, 'hyperplanes')
np.save('dual_numerators.npy', numi)
with open('dual_certificate.txt', 'w') as f:
    f.write('NP %d NS %d T %d S %d bound %d\n' % (NP, NS, T, S, bound))
