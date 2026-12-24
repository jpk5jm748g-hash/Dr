#!/usr/bin/env python3
"""Collect cert_<n>.json from all shards; recheck the interval arithmetic of the
absorption-norm trace bound from the stored exact residuals; report the tightest
certified transmission interval. Exit 1 if no shard produced a certificate."""
import sys,json,math,glob
from fractions import Fraction as Q
def sqrtup(q,s=10**12):
    n=math.isqrt(q.numerator*s*s//q.denominator); return Q(n+(Q(n*n,s*s)<q),s)
def sqrtdn(q,s=10**12):
    return Q(math.isqrt(q.numerator*s*s//q.denominator),s)
best=None;ok=0
for f in sorted(glob.glob(sys.argv[1]+'/**/cert_*.json',recursive=True)):
    for d in json.load(open(f)):
        V=Q(d['volume_residual_sq']);B=Q(d['boundary_residual_sq']);P=Q(d['outpower']);pin=Q(128,630)
        y=(sqrtup(B)+sqrtup(sqrtup(B)**2+Q(5,2)*sqrtup(V)**2))/8
        lo=max(Q(0),sqrtdn(P)-y)**2/pin; hi=min(Q(1),(sqrtup(P)+y)**2/pin)
        assert y==Q(d['trace_error_upper_imag']) and lo==Q(d['certified_transmission_lower_imag']) and hi==Q(d['certified_transmission_upper_imag']),f
        res=d['numerical_normal_equation_residual']
        print(f"n={d['n']} dof={d['dof']} trace<= {float(y):.6f} T in [{float(lo):.6f},{float(hi):.6f}] (manuscript rotation bound [{float(Q(d['certified_transmission_lower'])):.6f},{float(Q(d['certified_transmission_upper'])):.6f}]) solver_res={res:.2e}")
        ok+=1
        if best is None or hi-lo<best[1]-best[0]: best=(lo,hi,d['n'])
for f in sorted(glob.glob(sys.argv[1]+'/**/run_*.log',recursive=True)):
    if 'DEADLINE' in open(f,errors='replace').read(): print('PARTIAL (deadline):',f)
if not ok: print('FAIL: no certificate'); sys.exit(1)
print(f"PASS {ok} certificates; tightest n={best[2]}: T in [{float(best[0]):.7f}, {float(best[1]):.7f}]")
