#!/usr/bin/env python3
"""R06 exact scalar MQE certificates; floats generate candidates only."""
from fractions import Fraction as Q
from math import factorial, isqrt, sqrt
from pathlib import Path
import json
P=Path(__file__).resolve().parents[1]
B=Q(979,15); b=Q('65.2668'); C=40; K=Q('.02'); D=K/C; R=Q('.00015'); I=1000; Ec=Q('.0001'); L=2
GLOB=Q('3.065'); PI=Q('3.1415926'); IM=1+2*Q(1,2**100)/(1-Q(1,2**100))
def floor_grid(x,n): return Q((x*n).__floor__(),n)
def ceil_grid(x,n): return Q((x*n).__ceil__(),n)
def expup(x,n=20):
    assert 0<=x<n+2
    return sum(x**j/factorial(j) for j in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/Q(n+2))
def invsqrtup(x):
    n=10**7; z=Q(n*n)/x
    return Q(isqrt(z.numerator//z.denominator)+1,n)
def heat(t):
    assert L*L/(D*t)>100
    return ceil_grid(invsqrtup(PI*D*t)*IM,10**7)
def field(T):
    a=max(Q(0),80*(90-T)); lo,hi=0,15000000
    if not a:return Q('.15'),Q('.15')
    while hi-lo>1:
        m=(lo+hi)//2; E=Q(m,10**8); rem=I-E/R
        if rem>=0 and a**20*E/Ec<=rem**20:lo=m
        else:hi=m
    return Q(lo,10**8),Q(hi,10**8)
def gamma(z):
    if z<=84:return Q(0)
    if z>=90:return GLOB
    g=max(Q(0),ceil_grid((I*field(z)[1]-3*(z-B))/(z-b),10000))
    if g>=GLOB:return GLOB
    # For a<=T<=84, F<=0; on [84,z] compare at affine E_req.
    for T in (Q(84),z):
        E=(3*(T-B)+g*(T-b))/I
        rem=I-E/R; a=80*(90-T)
        assert E>0
        if rem>0 and a**20*E/Ec<rem**20:return GLOB
    return g

def verify_lower(QJ):
    dt=Q(1,4); m=QJ/C; amp=Q(1); rows=[]
    # On each slab a global-gamma continuation first bounds U, then a sharper
    # coefficient valid on the whole slab is used in the Duhamel comparison.
    for j in range(1,81):
        t0=(j-1)*dt;t1=j*dt
        g=GLOB
        if t0>0:
            # t -> exp(global*t/C)/sqrt(t) log convex; image bound is constant.
            cap=m*amp*max(heat(t0),expup(GLOB*dt/C)*heat(t1))
            z=ceil_grid(b+cap,10000)
            g=gamma(z)
        else:z=None
        amp=ceil_grid(amp*expup(g*dt/C),10**10)
        cap=m*amp*heat(t1)
        rows.append(dict(t=float(t1),gamma=float(g),slab_temp_upper=float(z) if z is not None else None,endpoint_excess_upper=float(cap)))
        if b+cap<Q('84.37'):return True,rows
    return False,rows
# search finite 0.1 J grid; each successful comparison is independent of monotonicity of algorithm.
bestQ=None; bestrows=None
for q10 in range(469,651):
    passed,rows=verify_lower(Q(q10,10))
    if passed:bestQ=Q(q10,10);bestrows=rows
assert bestQ>=Q('46.9')
print('lower',bestQ,bestrows[-1],flush=True)
# Lower potential table: monotone E, exact primitive of piecewise affine lower F.
h=Q(1,10); H=Q(0); G=Q(0); table=[(H,G)]
for j in range(500):
    s=j*h; f=I*field(B+s)[0]-3*s
    G+=H*h+f*h*h/2-h**3/2
    H+=f*h-Q(3,2)*h*h
    table.append((H,G))
# Candidate search: for each peak and number of segments use exact potential
# values converted to floats, choose widths from a Lagrange multiplier.
# Final witness is checked exclusively in rational arithmetic.
best=None
for p in range(330,501):
    for count in (4,8,12,20):
        idx=sorted(set(round(p*j/count) for j in range(count+1)))
        xs=[j*h for j in idx]
        A=[K*(y-x)**2/2 for x,y in zip(xs,xs[1:])]
        w=[(x+y)/2 for x,y in zip(xs,xs[1:])]
        v=[(table[j][1]-table[i][1])/((j-i)*h) for i,j in zip(idx,idx[1:])]
        peak=xs[-1]; hp=table[p][0]
        if hp<=0:continue
        aa=list(map(float,A)); ww=list(map(float,w)); vv=list(map(float,v))
        crit=min([float(peak/hp)]+[wi/vi for wi,vi in zip(ww,vv) if vi>0])
        low,high=0.,crit*(1-1e-10)
        def widths(lam):return [sqrt(lam*ai/(wi-lam*vi)) for ai,wi,vi in zip(aa,ww,vv)]
        def energy(ls):return sum(ai/l-vi*l for ai,vi,l in zip(aa,vv,ls))
        if energy(widths(high))<0:
            for _ in range(45):
                mid=(low+high)/2
                if energy(widths(mid))>0:low=mid
                else:high=mid
        ls=[max(Q(1,100000),ceil_grid(Q(str(l)),100000)) for l in widths(high)]
        en=sum(ai/l-vi*l for ai,vi,l in zip(A,v,ls))
        plateau=max(Q(0),ceil_grid((en+Q('.01'))/hp,100000))
        en-=plateau*hp
        QJ=C*(sum(wi*l for wi,l in zip(w,ls))+peak*plateau)
        support=sum(ls)+plateau
        if en>=0 or support>=L:continue
        if best is None or QJ<best[0]:best=(QJ,idx,ls,plateau,en,support)
assert best and best[0]<Q('400.14')
QJ,idx,ls,plateau,en,support=best
print('upper',float(QJ),'support',float(support),'peak',idx[-1]/10, 'energy',float(en),flush=True)
out=dict(status='PASS',lower_J=float(bestQ),lower_rows=bestrows,upper_J=float(QJ),upper_exact_J=str(QJ),upper_witness=dict(temperature_breaks_above_B_K=[i/10 for i in idx],ramp_widths_m=[str(l) for l in ls],plateau_m=str(plateau),support_m=float(support),energy_upper_exact_WK=str(en),energy_upper_WK=float(en)),interior_upper_J=float(2*QJ))
(P/'data/r06_mqe.json').write_text(json.dumps(out,indent=2)+'\n')
