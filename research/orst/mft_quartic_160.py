#!/usr/bin/env python3
"""ORST 15.3 / S20: exact rational certificate.
For every real e in [L0/10, L1/10] (field cells of width 1/10) and every 0<|mu|<=1,
  D_e(mu) <= 6 mu^2 + e mu^4,
using only Lemma 25.2 (263),(264) of the chapter, He(0) <= e, and pi in (157/50, 22/7).
Usage: mft_quartic_160.py i0 i1   (field cells i0 <= i < i1, e in [i/10,(i+1)/10])"""
import sys, json, math
from fractions import Fraction as F
P=F(22,7); N=4000; B=10**15; S=10**9
i0,i1=int(sys.argv[1]),int(sys.argv[2])
def ceilF(q): return -((-q.numerator)//q.denominator)
out=[];worst=None
for i in range(i0,i1):
    l=F(i,10); h=F(i+1,10); k=P/l
    # d0 lower: floor(isqrt(floor(S^2 (1-4P^2/l^2))))/S
    d0=F(math.isqrt((S*S*(1-4*P*P/(l*l))).__floor__()),S)
    mu0=F(1,25)
    g=P*P/((1-mu0*mu0)*(1-mu0-k)**3)          # increasing g, f(x)=x g(x)
    assert g/2 <= 6, ('small-mass',i)          # => D<=6mu^2 on 0<mu<=1/25
    s=ceilF(B*g*mu0*mu0/2)                     # scaled upper bound of I_e(1/25)
    inf=False; mn=None
    for j in range(N//25,N):
        x=F(j,N); r=F(j+1,N)
        if not inf:
            if 1-r-k>0: s+=ceilF(B*P*P*r/((1-r*r)*(1-r-k)**3)/N)
            else: inf=True
        Hl=min(l*l*(1-r*r)/8, l*l*d0*(1-r)/(4+l*(1-r)))
        U=h-Hl
        if not inf: U=min(U,F(s,B))
        V=6*x*x+l*x**4
        assert U<V, ('cell',i,j)
        q=V/U
        if mn is None or q<mn: mn=q
    out.append([str(l),str(h),float(mn)])
    if worst is None or mn<worst: worst=mn
json.dump({'cells_field':i1-i0,'cells_mass_per_field':N-N//25,'min_ratio_V_over_U':float(worst),'rows':out},open('cert_%d_%d.json'%(i0,i1),'w'),indent=0)
print('OK',i0,i1,'min V/U',float(worst))
