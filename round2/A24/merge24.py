#!/usr/bin/env python3
"""A24 merge: tile the window by resolved shard records, concatenate their cell labels in frequency order and check
the connectedness pattern.

Records: every a24_*.json under the given directories (full pieces a24_KKKK.json and split sub-pieces
a24_KKKK_JJ.json).  Only records with no unresolved cell are used; starting at -25.72 the record starting exactly at the
current point with the largest end is taken, until 26.11 (exact decimals).  A gap = NOT CERTIFIED.

Rule (README.md), with i1/i2 the first/last IN cell:
  * every cell left of i1 is O or T+, every cell right of i2 is O or T-;
  * between i1 and i2 every maximal non-IN run is of the form T+* T-* (g increasing, then decreasing; in particular a
    T- run or a T+ run alone).  On such a run min g is attained at one of its two end points, and each end point is
    also a point of an adjacent IN cell (consecutive cells share their end point exactly), where g >= THR_IN.  Hence
    g >= THR_IN >= peak^2/2 on the whole run, and [start of i1, end of i2] lies in H;
  * left of i1, on a T+ run g increases, so a point of H in it forces the rest of the run into H, and the run ends at
    i1 or at an O cell (where g < p0^2/2 <= peak^2/2 on the closed cell): so H meets the left part only in runs
    attached to the IN block; symmetrically on the right.  Hence H is one interval.
Also: p0 > 0.9441 (so peak^2/2 >= p0^2/2 > the stop bound 0.9441^2/2 used outside the window), and every cell has
sup g <= 2 THR_IN (so peak^2/2 <= THR_IN).
usage: merge24.py NPIECES_UNUSED dir [dir ...]   (old form: merge24.py dir NPIECES is accepted too)"""
import sys, json, glob, re
from fractions import Fraction as F

args = sys.argv[1:]
dirs = [a for a in args if not re.fullmatch(r'\d+', a)]
rs = []
for d in dirs:
    for fn in glob.glob(d + '/**/a24_*.json', recursive=True):
        try:
            r = json.loads(open(fn).read().strip().splitlines()[-1])
            if 'lo_offset' in r: r['_file'] = fn; rs.append(r)
            else: print('no result in', fn, r)
        except Exception as e: print('unreadable', fn, e)
good = [r for r in rs if not r['unresolved'] and r['p0_gt_0.9441']]
print('records', len(rs), 'resolved', len(good))
by = {}
for r in good:
    a = F(r['lo_offset'])
    if a not in by or F(r['hi_offset']) > F(by[a]['hi_offset']): by[a] = r
ok = True; cur = F('-25.72'); END = F('26.11'); used = []
while cur < END:
    if cur not in by:
        ok = False
        nxt = min([a for a in by if a > cur], default=END)
        print('gap (no resolved record) from', float(cur), 'to', float(nxt)); cur = nxt; continue
    r = by[cur]; used.append(r); cur = F(r['hi_offset'])
if cur != END: ok = False; print('window not covered exactly, ends at', cur)
for r in used:
    if r['max_g_upper'] > 2 * r['thr_in']: ok = False; print('sup g too large in', r['lo_offset'])
labs = ''.join(lab * cnt for r in used for lab, lo, hi, cnt in r['runs'])
i1, i2 = labs.find('I'), labs.rfind('I')
if i1 < 0: ok = False; print('no IN cell')
else:
    if not set(labs[:i1]) <= {'O', '+'}: ok = False; print('bad label left of the passband')
    if not set(labs[i2 + 1:]) <= {'O', '-'}: ok = False; print('bad label right of the passband')
    for m in re.finditer(r'[^I]+', labs[i1:i2 + 1]):
        if not re.fullmatch(r'\+*-*', m.group()): ok = False; print('non-monotone run between IN cells at cell', i1 + m.start(), m.group()[:20])
runs = []
for c in labs:
    if runs and runs[-1][0] == c: runs[-1][1] += 1
    else: runs.append([c, 1])
out = dict(records=len(used), split_records=sum(1 for r in used if re.search(r'a24_\d{4}_\d{2}\.json$', r['_file'])),
           cells=len(labs), label_runs=runs, thr_in=used[0]['thr_in'] if used else None,
           p0_lower=min((r['p0_lower'] for r in used), default=None), max_g_upper=max((r['max_g_upper'] for r in used), default=None),
           certified=ok)
print(json.dumps(out)); json.dump(out, open('final_A24.json', 'w'), indent=1)
print('CERTIFIED' if ok else 'NOT CERTIFIED'); sys.exit(0 if ok else 1)
