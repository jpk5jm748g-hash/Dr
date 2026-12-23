#!/usr/bin/env python3
"""
Exact rational verification of the piecewise-linear subsolution produced by
tools/qp_lp.py.  Nothing here is floating point except the input file: every
node coordinate and every nodal value is converted to its exact binary rational,
each exponential is enclosed by the Taylor series with an explicit tail bound,
and each rate is bounded by its values at the triangle vertices (every rate is
monotone in x and y).  Prints the certified lower bound for W.
"""
import sys, json
from fractions import Fraction as Fr
import numpy as np

j = v = Fr(1,2000); d = Fr(1,10); u = Fr(551,500); b = Fr(1); c = Fr(9); r = Fr(1,1000)
NU = [(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(-1,1),(1,-1)]

def rates(x, y):
    return [j+u*x, d*x+b*x*x, j+u*y, d*y+b*y*y, v, c*x*y, r*x, r*y]

def exp_bounds(q, N=36):
    neg = q < 0; a = -q if neg else q
    t = Fr(1); s = Fr(1)
    for k in range(1, N+1):
        t = t*a/k; s += t
    if a >= N: raise ValueError('series too short for %s' % a)
    tail = t*a/(N+1)/(1 - a/(N+2))
    lo, hi = s, s+tail
    return (1/hi, 1/lo) if neg else (lo, hi)

def verify(Ufile, Mfile):
    U = np.load(Ufile); XN = np.load(Mfile); YN = XN.copy()
    NX, NY = len(XN), len(YN); idx = lambda i,k: i*NY+k
    XF = [Fr(x) for x in XN]; YF = [Fr(y) for y in YN]; UF = [Fr(x) for x in U]
    worst = None; bad = 0
    for i in range(NX-1):
        for k in range(NY-1):
            hx = XF[i+1]-XF[i]; hy = YF[k+1]-YF[k]
            for typ in (0,1):
                if typ == 0:
                    p1 = (UF[idx(i+1,k)]-UF[idx(i,k)])/hx
                    p2 = (UF[idx(i,k+1)]-UF[idx(i,k)])/hy
                    VX = [XF[i],XF[i+1],XF[i]]; VY = [YF[k],YF[k],YF[k+1]]
                else:
                    p1 = (UF[idx(i+1,k+1)]-UF[idx(i,k+1)])/hx
                    p2 = (UF[idx(i+1,k+1)]-UF[idx(i+1,k)])/hy
                    VX = [XF[i+1],XF[i],XF[i+1]]; VY = [YF[k+1],YF[k+1],YF[k]]
                RV = [rates(VX[m],VY[m]) for m in range(3)]
                H = Fr(0)
                for n,(nx,ny) in enumerate(NU):
                    elo, ehi = exp_bounds(p1*nx + p2*ny)
                    lo = min(RV[m][n] for m in range(3)); hi = max(RV[m][n] for m in range(3))
                    H += max(hi*(ehi-1), lo*(ehi-1), hi*(elo-1), lo*(elo-1))
                if worst is None or H > worst: worst = H
                if H > 0: bad += 1
    dg = min(UF[idx(i,i)] for i in range(1, min(NX,NY)))
    fr = min([UF[idx(NX-1,k)] for k in range(NY)] + [UF[idx(i,NY-1)] for i in range(NX)])
    si = int(np.searchsorted(XN, 0.999749937)) - 1
    st = max(UF[idx(si,0)], UF[idx(si+1,0)], UF[idx(si,1)], UF[idx(si+1,1)])
    bound = min(dg, fr) - st
    ok = (bad == 0)
    print('exact max over all triangles of sup_T H = %.6g' % float(worst))
    print('violating triangles: %d' % bad)
    print('CERTIFIED: W >= %s  (= %.9f)' % (bound, float(bound)) if ok else
          'NOT A CERTIFICATE (violations present); best value would be %.9f' % float(bound))
    json.dump(dict(certified=ok, bound=float(bound), bound_exact=[bound.numerator, bound.denominator],
                   maxH=float(worst), violating=bad), open('qp_certificate.json','w'), indent=1)
    return ok

if __name__ == '__main__':
    verify(sys.argv[1], sys.argv[2])
