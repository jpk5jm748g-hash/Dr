#!/usr/bin/env python3
"""A24 split runner: sub-pieces of the pieces listed in split24.json.  Piece k of NPIECES of [-25.72, 26.11] MHz is cut
into SPLIT equal sub-pieces (exact terminating decimals); job s runs the sub-pieces s*P .. s*P+P-1 of the flattened
list in parallel, each with the full deadline.
usage: run24s.py BIN split24.json JOB PER_JOB DEADLINE_S OUTDIR        (JOB = -1: print the job matrix)"""
import sys, os, json, subprocess
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
b, spec = sys.argv[1], json.load(open(sys.argv[2]))
N, S, pieces = spec['npieces'], spec['split'], spec['pieces']
subs = [(k, j) for k in pieces for j in range(S)]
s, P = int(sys.argv[3]), int(sys.argv[4])
if s < 0:
    print('MATRIX=' + json.dumps(list(range((len(subs) + P - 1) // P)))); sys.exit(0)
dl, out = sys.argv[5], sys.argv[6]
os.makedirs(out, exist_ok=True)
lo, hi = F('-25.72'), F('26.11')
def dec(x):
    v = x * 10**20; assert v.denominator == 1
    sign = '-' if v < 0 else ''; v = abs(int(v)); ip, fp = divmod(v, 10**20)
    return '%s%d.%020d' % (sign, ip, fp)
def one(kj):
    k, j = kj
    a0, c0 = lo + (hi - lo) * k / N, lo + (hi - lo) * (k + 1) / N
    a, c = a0 + (c0 - a0) * j / S, a0 + (c0 - a0) * (j + 1) / S
    r = subprocess.run([b, dec(a), dec(c), '0.02'], capture_output=True, text=True, env=dict(os.environ, DEADLINE=dl))
    last = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else '{"error": "no output", "rc": %d}' % r.returncode
    open(os.path.join(out, 'a24_%04d_%02d.json' % (k, j)), 'w').write(last + '\n')
    return k, j, r.returncode
with ThreadPoolExecutor(os.cpu_count() or 2) as ex:
    for k, j, rc in ex.map(one, subs[s * P:s * P + P]): print('piece', k, 'sub', j, 'rc', rc, flush=True)
