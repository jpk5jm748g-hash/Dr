#!/usr/bin/env python3
"""A24 shard runner: piece k of NPIECES of the window [-25.72, 26.11] MHz (offsets from f0, exact decimals);
shard s runs pieces s*P .. s*P+P-1 in parallel.  usage: run24.py BIN SHARD PIECES_PER_SHARD NPIECES DEADLINE_S OUTDIR"""
import sys, os, subprocess
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
b, s, P, N, dl, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
os.makedirs(out, exist_ok=True)
lo, hi = F('-25.72'), F('26.11')
def dec(x):   # exact terminating decimal of a dyadic-denominator fraction
    s_ = format(x.numerator * 10**20 // x.denominator, 'd') if x >= 0 else None
    assert (x * 10**20).denominator == 1
    v = x * 10**20; sign = '-' if v < 0 else ''; v = abs(int(v)); ip, fp = divmod(v, 10**20)
    return '%s%d.%020d' % (sign, ip, fp)
def one(k):
    a, c = lo + (hi - lo) * k / N, lo + (hi - lo) * (k + 1) / N
    r = subprocess.run([b, dec(a), dec(c), '0.02'], capture_output=True, text=True, env=dict(os.environ, DEADLINE=dl))
    open(os.path.join(out, 'a24_%04d.json' % k), 'w').write(r.stdout.strip().splitlines()[-1] + '\n')
    return k, r.returncode
with ThreadPoolExecutor(os.cpu_count() or 2) as ex:
    for k, rc in ex.map(one, range(s * P, s * P + P)): print('piece', k, 'rc', rc)
