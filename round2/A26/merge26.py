#!/usr/bin/env python3
"""A26 merge: every shard JSON certified, the shard f-ranges tile [1705, 1795] exactly, report the global suprema.
usage: merge26.py results_dir NSHARDS   (exit 0 iff the bounds (255) are certified on the whole box)"""
import sys, json, glob
from fractions import Fraction as F
rs = []
for fn in glob.glob(sys.argv[1] + '/**/a26_*.json', recursive=True):
    try: rs.append(json.loads(open(fn).read().strip().splitlines()[-1]))
    except Exception as e: print('unreadable', fn, e)
n = int(sys.argv[2])
rs.sort(key=lambda r: F(r['f'][0]) if isinstance(r['f'][0], str) else F(repr(r['f'][0])))
ok = len(rs) == n
cur = F(1705)
for r in rs:
    lo, hi = F(str(r['f'][0])), F(str(r['f'][1]))
    if lo != cur: ok = False; print('gap/overlap at', float(cur), float(lo))
    cur = hi
    if not r.get('certified') or r.get('failed_boxes', 1): ok = False; print('shard not certified:', r)
if cur != F(1795): ok = False; print('range ends at', float(cur))
out = dict(shards=len(rs), expected=n, sup_sum_dSrv_upper=max((r['sup_sum_dSrv_upper'] for r in rs), default=None),
           sup_sum_dSfw_upper=max((r['sup_sum_dSfw_upper'] for r in rs), default=None), targets=[0.83843509, 0.97695177],
           boxes=sum(r['boxes'] for r in rs), certified=ok)
print(json.dumps(out, indent=1)); json.dump(out, open('final_A26.json', 'w'), indent=1)
print('CERTIFIED' if ok else 'NOT CERTIFIED'); sys.exit(0 if ok else 1)
