#!/usr/bin/env python3
"""138 verify: usage verify.py <mode> <log>, mode = full | target:<value>.
full: exit 0 iff the log of bb138m reports CERTIFIED and an enclosure of J* contained in the manuscript interval
[0.314348881928526, 0.314348881929086].  target:v : exit 0 iff bb138 reports 'target v CERTIFIED'."""
import sys, re
mode, log = sys.argv[1], open(sys.argv[2]).read()
print(log[-1500:])
if mode == 'full':
    ok = 'CERTIFIED J >= min over 4 corners everywhere' in log
    m = re.search(r'hence J\* in \[([0-9.]+), ([0-9.]+)\]', log)
    if ok and m:
        lo, hi = m.group(1), m.group(2)
        from fractions import Fraction as F
        inside = F('0.314348881928526') <= F(lo) and F(hi) <= F('0.314348881929086')
        print('J* enclosure [%s, %s]; inside manuscript interval: %s' % (lo, hi, inside))
        sys.exit(0 if inside else 1)
    print('NOT CERTIFIED'); sys.exit(1)
v = float(mode.split(':')[1])
m = re.search(r'target ([0-9.]+) CERTIFIED', log)
ok = bool(m) and abs(float(m.group(1)) - v) < 1e-12
print('target %.6f certified: %s' % (v, ok)); sys.exit(0 if ok else 1)
