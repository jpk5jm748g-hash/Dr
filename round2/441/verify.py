#!/usr/bin/env python3
"""441 verify: usage verify.py <T>.  Exit 0 iff f441_T<T>.json exists, says certified, and the enclosure is ordered."""
import sys, json
from decimal import Decimal as Dm
T = sys.argv[1]
try:
    r = json.load(open('f441_T%s.json' % T))
except FileNotFoundError:
    print('NOT CERTIFIED: no f441 result for T =', T); sys.exit(1)
lo, hi = map(Dm, r['Emax'])
ok = r.get('certified') is True and r['T'] == T and lo <= hi and Dm(r['C'][0]) < Dm(r['C'][1])
print('T = %s K: max core |E| in [%.3f, %.3f] V/m, C* in (%s, %s): %s' % (T, lo, hi, r['C'][0], r['C'][1], 'CERTIFIED' if ok else 'FAIL'))
sys.exit(0 if ok else 1)
