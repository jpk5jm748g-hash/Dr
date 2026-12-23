#!/usr/bin/env python3
"""156 sharded: intersection of the per-n rigorous enclosures of the (0,0) Galerkin entry.  usage: intersect.py <dir>"""
import sys, json, glob, os
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
rs = []
for f in glob.glob(os.path.join(sys.argv[1], '**', 'merged_156_n*.json'), recursive=True):
    x = json.load(open(f)); rs.append((x['n'], F(x['Galerkin00'][0]), F(x['Galerkin00'][1])))
rs.sort()
for n, lo, hi in rs: print('n=%5d: (0,0) entry in [%.13e, %.13e] m^3, width %.3e' % (n, lo, hi, hi - lo))
if not rs: print('no merged enclosure'); sys.exit(1)
lo = max(r[1] for r in rs); hi = min(r[2] for r in rs)
print('intersection: [%.13e, %.13e] m^3 (width %.3e)%s' % (lo, hi, hi - lo, '' if lo <= hi else '  EMPTY: contradiction, check!'))
json.dump(dict(intersection=[str(lo), str(hi)], float=[float(lo), float(hi)], ns=[r[0] for r in rs]), open('intersect_156.json', 'w'))
sys.exit(0 if lo <= hi and len(rs) >= 1 else 1)
