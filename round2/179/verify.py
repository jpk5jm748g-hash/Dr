#!/usr/bin/env python3
"""179 acceptance.
  python3 verify.py shard result_<s>.json         -> exit 0 iff that shard certified every cell of its segments
  python3 verify.py merge <nshards> <dir> <polygon_log>
        -> exit 0 iff every shard result is present and certified, the shards cover base segments 0..191 exactly
           once, all used the same m, and the archived exact polygon check reports winding_exact = 2 for n=2,4,6,8.
"""
import sys, json, glob, os, ast
def fail(msg): print('NOT CERTIFIED:', msg); sys.exit(1)
if sys.argv[1] == 'shard':
    r = json.load(open(sys.argv[2]))
    if not r.get('certified'): fail(f"shard {r.get('shard')}: failed cells {r.get('failed')[:5]} timeout={r.get('timeout', False)}")
    print('shard', r['shard'], 'certified', r['cells'], 'cells, worst ratio', r['worst_ratio']); sys.exit(0)
K = int(sys.argv[2]); files = glob.glob(os.path.join(sys.argv[3], '**', 'result_*.json'), recursive=True)
res = {}
for f in files:
    r = json.load(open(f)); res[r['shard']] = r
if sorted(res) != list(range(K)): fail(f'missing shards {sorted(set(range(K)) - set(res))}')
segs = sorted(j for r in res.values() for j in r['segments'])
if segs != list(range(192)): fail('segments not covered exactly once')
if len({r['m'] for r in res.values()}) != 1 or any(r['nshards'] != K for r in res.values()): fail('inconsistent shard parameters')
bad = [s for s, r in res.items() if not r['certified']]
if bad: fail(f'uncertified shards {bad}')
wind = {}
for line in open(sys.argv[4]):
    line = line.strip()
    if line.startswith('{') and 'winding_exact' in line:
        d = ast.literal_eval(line); wind[d['rank']] = d['winding_exact']
if wind != {2: 2, 4: 2, 6: 2, 8: 2}: fail(f'polygon winding check {wind}')
worst = {n: max(r['worst_ratio'][n] for r in res.values()) for n in ('2', '4', '6', '8')}
print('CERTIFIED: ||M_n - P_n|| < Rouche tolerance on all', sum(r['cells'] for r in res.values()),
      'cells of the 192 base segments; worst ratio (bound/tolerance) per rank', worst)
print('=> det M_n != 0 on the contour and wind det M_n = 2 for n = 2, 4, 6, 8 (Theorem 179).')
