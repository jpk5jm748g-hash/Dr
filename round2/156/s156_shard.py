#!/usr/bin/env python3
"""156 shard: exact-rational enclosure of  sum_{j in shard} (2pi/n) a rho_j I_j  over phi-subintervals j of [0,2pi]
(the n-subinterval partition used by s156c.py, unchanged).  usage: s156_shard.py n shard nshards out.json"""
import sys, json, time
sys.set_int_max_str_digits(0)
src = open(__file__.replace('s156_shard.py', 's156c.py')).read().split("if __name__")[0]
exec(src)
n, s, K, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
N = 4096
SCALE = 10**60
js = [j for j in range(n) if j % K == s]
t0 = time.time(); Slo = F(0); Shi = F(0)
for j in js:
    t0j = (2*PI.lo*j/n, 2*PI.hi*j/n); t1j = (2*PI.lo*(j+1)/n, 2*PI.hi*(j+1)/n)
    cl, ch = cosrange(t0j, t1j); rlo = R + a*cl; rhi = R + a*ch
    lo, hi, _, _ = bounds_rho(rlo, rhi, N, 0, 0)
    Slo += 2*PI.lo/n*a*rlo*lo; Shi += 2*PI.hi/n*a*rhi*hi
    # directed outward rounding to denominator 10^60 (keeps fractions small; rigorous: Slo down, Shi up)
    Slo = F((Slo.numerator*SCALE)//Slo.denominator, SCALE); Shi = F(-((-Shi.numerator*SCALE)//Shi.denominator), SCALE)
    print('j=%d done %.0fs' % (j, time.time()-t0), flush=True)
json.dump(dict(item='156', n=n, shard=s, nshards=K, js=js, Slo=str(Slo), Shi=str(Shi), seconds=time.time()-t0), open(out, 'w'))
print('shard', s, 'of', K, 'n=', n, ':', float(Slo), float(Shi))
