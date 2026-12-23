#!/usr/bin/env python3
"""156 merge/verify: usage verify.py n nshards dir.
Sums the exact shard fractions, checks every j in 0..n-1 appears exactly once, recomputes the mode-remainder bounds,
and prints the (0,0) Galerkin diagonal enclosure  2pi * int_0^2pi a rho I dphi.  Exit 0 iff complete and Slo<=Shi,
and the enclosure is not wider than the round-2 n=64 enclosure."""
import sys, json, glob, os
sys.set_int_max_str_digits(0)
here = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(here, 's156c.py')).read().split("if __name__")[0])
n, K, d = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rs = [json.load(open(f)) for f in glob.glob(os.path.join(d, '**', 'shard_*.json'), recursive=True)]
rs = [r for r in rs if r['item'] == '156' and r['n'] == n and r['nshards'] == K]
seen = sorted(j for r in rs for j in r['js'])
if seen != list(range(n)):
    print('INCOMPLETE: subintervals present', len(seen), 'of', n); sys.exit(1)
Slo = sum((F(r['Slo']) for r in rs), F(0)); Shi = sum((F(r['Shi']) for r in rs), F(0))
assert Slo <= Shi
glo, ghi = 2*PI.lo*Slo, 2*PI.hi*Shi
print('n=%d: int_0^2pi a rho I dphi in [%.10e, %.10e] m^3, rel width %.3e' % (n, Slo, Shi, (Shi-Slo)/Slo))
print('Galerkin diagonal (0,0) = 2pi * that in [%.10e, %.10e] m^3' % (glo, ghi))
for (m, q) in [(1, 1), (8, 8), (48, 48)]:
    _, _, rb, old = bounds_rho(R-a, R+a, 4096, m, q)
    print('N=4096 all phi (m,q)=(%d,%d): |r| <= %.4e' % (m, q, rb))
print('mode correction |delta| <= 4 pi^2 a R |r|max, 4pi^2 aR = %.6e m^2' % float(4*PI.hi*PI.hi*a*R))
ref = (F('1.2941694495e-09'), F('1.3026862717e-09'))   # round-2 n=64 enclosure (printed, rounded outward)
json.dump(dict(n=n, Galerkin00=[str(glo), str(ghi)], float=[float(glo), float(ghi)]), open('merged_156.json', 'w'))
ok = ghi - glo <= (ref[1] - ref[0]) * F(1001, 1000)
print('CERTIFIED (enclosure valid; width %.3e vs n=64 width %.3e)' % (ghi-glo, ref[1]-ref[0]) if ok else 'enclosure valid but not narrower than n=64')
sys.exit(0 if ok else 1)
