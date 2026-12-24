# Combines the node enclosures into the continuous bound (exact rational arithmetic).
import sys, glob
from fractions import Fraction as F
N = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
rows = {}
for fn in sys.argv[2:] or sorted(glob.glob('results/**/r%d_*.txt' % N, recursive=True)):
    for l in open(fn):
        x = l.split(); rows[int(x[0])] = (F(float.fromhex(x[1])), F(float.fromhex(x[2])))
missing = sorted(set(range(N)) - set(rows))
if missing:
    print('INCOMPLETE: %d nodes missing, first %s' % (len(missing), missing[:10])); sys.exit(1)
hi = max(h for l, h in rows.values()); lo = min(l for l, h in rows.values())
half = (hi - lo) / 2
width = max(h - l for l, h in rows.values())
pi_hi = F(314159265358979324, 10**17)
dGreen = 2 * F(1203, 1000) * F(1509625, 1000) / F(N)**3  ; dPF = F(148351, 10**9); curv = F(14782, 100) + 268
interp = pi_hi**2 / (2 * N * N) * curv
tot = half + dGreen + dPF + interp
print('nodes', N, 'max node enclosure width %.3e' % float(width))
print('max_j |r_j + c*| <= %.12f (c* = -(hi+lo)/2 = %.12f)' % (float(half), float(-(hi + lo) / 2)))
print('interp term %.6e  total bound %.9f  target 0.00375  pass=%s' % (float(interp), float(tot), tot < F(375, 10**5)))
print('margin %.6e' % float(F(375, 10**5) - tot))
lo_hi = max(l for l, h in rows.values()); hi_lo = min(h for l, h in rows.values())
low = (lo_hi - hi_lo) / 2 - dGreen - dPF
print('lower bound for every gauge: sup|e| >= %.9f' % float(low))
sys.exit(0 if tot < F(375, 10**5) else 2)
