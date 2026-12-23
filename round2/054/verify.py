#!/usr/bin/env python3
"""054 verify.
  verify.py shard <result.json>            : exit 0 iff this shard is certified.
  verify.py merge <T_W> <nshards> <dir>    : exit 0 iff every shard 0..nshards-1 for this T is present and certified.
"""
import sys, json, glob, os
mode = sys.argv[1]
if mode == 'shard':
    r = json.load(open(sys.argv[2]))
    print(json.dumps(r))
    sys.exit(0 if r.get('certified') is True and r.get('status') == 0 else 1)
T, K, d = sys.argv[2], int(sys.argv[3]), sys.argv[4]
got = {}
for f in glob.glob(os.path.join(d, '**', 'result.json'), recursive=True):
    r = json.load(open(f))
    if r.get('item') == '054' and r.get('T_W') == T and r.get('nshards') == K:
        got[r['shard']] = r
missing = [j for j in range(K) if j not in got]
bad = [j for j in range(K) if j in got and not (got[j]['certified'] is True and got[j]['status'] == 0)]
# coverage check: consecutive shard f-intervals must abut exactly and span [1,6]
ok_cov = not missing and got[0]['f_lo'] == 1.0 and got[K-1]['f_hi'] == 6.0 and all(got[j]['f_hi'] == got[j+1]['f_lo'] for j in range(K-1))
boxes = sum(r['boxes'] for r in got.values())
print('T = %s W: shards found %d/%d, missing %s, not certified %s, coverage %s, total boxes %d' % (T, len(got), K, missing, bad, ok_cov, boxes))
if not missing and not bad and ok_cov:
    print('CERTIFIED: P_IIP3 proxy >= %s W on the whole 5-D box (all %d shards).' % (T, K))
    sys.exit(0)
print('NOT CERTIFIED at T = %s W.' % T)
sys.exit(1)
