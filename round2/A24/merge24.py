#!/usr/bin/env python3
"""A24 merge: concatenate the cell labels of all shards in frequency order and check the connectedness pattern.
Rule (README.md): with i1/i2 the first/last IN cell, every cell between them is IN, every cell left of i1 is O or T+,
every cell right of i2 is O or T-.  Also: no unresolved cell, p0 > 0.9441 (so peak^2/2 >= p0^2/2 > the stop bound
0.9441^2/2 used outside the window), every cell has sup g <= 2 THR_IN (so peak^2/2 <= THR_IN), shards tile the window.
usage: merge24.py results_dir NSHARDS"""
import sys, json, glob
from fractions import Fraction as F
rs = []
for fn in glob.glob(sys.argv[1] + '/**/a24_*.json', recursive=True):
    try: rs.append(json.loads(open(fn).read().strip().splitlines()[-1]))
    except Exception as e: print('unreadable', fn, e)
n = int(sys.argv[2]); ok = len(rs) == n
if not ok: print('shards found', len(rs), 'expected', n)
rs.sort(key=lambda r: F(r['lo_offset']))
cur = F('-25.72')
for r in rs:
    if F(r['lo_offset']) != cur: ok = False; print('gap at', r['lo_offset'])
    cur = F(r['hi_offset'])
    if r['unresolved'] or not r['p0_gt_0.9441']: ok = False; print('shard failed', r['lo_offset'], r['unresolved'])
    if r['max_g_upper'] > 2 * r['thr_in']: ok = False; print('sup g too large in shard', r['lo_offset'])
if cur != F('26.11'): ok = False; print('window not covered, ends at', cur)
labs = ''.join(lab * cnt for r in rs for lab, lo, hi, cnt in r['runs'])
i1, i2 = labs.find('I'), labs.rfind('I')
if i1 < 0: ok = False; print('no IN cell')
else:
    if set(labs[i1:i2 + 1]) != {'I'}: ok = False; print('non-IN cell between IN cells')
    if not set(labs[:i1]) <= {'O', '+'}: ok = False; print('bad label left of the passband')
    if not set(labs[i2 + 1:]) <= {'O', '-'}: ok = False; print('bad label right of the passband')
runs = []
for c in labs:
    if runs and runs[-1][0] == c: runs[-1][1] += 1
    else: runs.append([c, 1])
out = dict(shards=len(rs), cells=len(labs), label_runs=runs, thr_in=rs[0]['thr_in'] if rs else None,
           p0_lower=min((r['p0_lower'] for r in rs), default=None), max_g_upper=max((r['max_g_upper'] for r in rs), default=None),
           certified=ok)
print(json.dumps(out)); json.dump(out, open('final_A24.json', 'w'), indent=1)
print('CERTIFIED' if ok else 'NOT CERTIFIED'); sys.exit(0 if ok else 1)
