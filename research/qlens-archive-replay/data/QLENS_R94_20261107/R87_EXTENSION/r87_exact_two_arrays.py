#!/usr/bin/env python3
"""Q-LENS R87 exact-rational independent dual tests for frozen R86 spline lifts.

This verifier uses only R86 stored original complex arrays, frozen dyadic
SciPy cardinal-cubic polynomials, exact polynomials and pi bounds. It never
calculates the singular Green integral numerically. It certifies global
L2 residual LOWER bounds for two specific reconstructed fields, not upper bounds.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
from math import comb
from hashlib import sha256
from decimal import Decimal,localcontext
import json,sys,time, numpy as np
ROOT=Path(__file__).resolve().parent; REF=ROOT.parent
sys.path.insert(0,str(REF/'R67_EXTENSION'))
from r67_vector_26_modes import Problem
A=F(1,40);L=F(1,100);BETA=F(1,2);DELTA=F(3,100);KR=F(60_000_000_000,299_792_458)

def asq(x):return F.from_float(float(x))
def integrate_shift(lo,hi,c0,n,pw):
    return sum((F(comb(pw,j))*(-c0)**(pw-j)*(hi**(n+j+1)-lo**(n+j+1))/F(n+j+1) for j in range(pw+1)),F(0))
def cardinal_moments(c,knots,scale,lo,hi,powers):
    N=len(knots); assert c.shape==(4,N-1,N)
    grid=[lo]+[asq(x)/scale for x in knots]+[hi]
    knots=[asq(x)/scale for x in knots]
    out={e:[F(0)]*N for e in powers}
    for s in range(len(grid)-1):
        j=max(0,min(s-1,N-2)); l,h=grid[s:s+2]; k=knots[j]
        assert h>l
        v={(e,p):integrate_shift(l,h,k,e,p) for e in powers for p in range(4)}
        for i in range(N):
            for p in range(4):
                a=asq(c[3-p,j,i])*scale**p
                if not a: continue
                for e in powers: out[e][i]+=a*v[e,p]
    return out

def padd(a,b):
    z=[F(0)]*max(len(a),len(b))
    for i,t in enumerate(a):z[i]+=t
    for i,t in enumerate(b):z[i]+=t
    return z

def pscale(a,c):return [u*c for u in a]
def pmul(a,b):
    r=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        if u:
            for j,v in enumerate(b):r[i+j]+=u*v
    return r

def pdiff(a,n=1):
    for _ in range(n):a=[F(i)*a[i] for i in range(1,len(a))] or [F(0)]
    return a

def cheb(n,x):
    if n==0:return [F(1)]
    if n==1:return x
    u=[F(1)];v=x
    for j in range(2,n+1):u,v=v,padd(pscale(pmul(x,v),F(2)),pscale(u,F(-1)))
    return v

def int01(a):return sum((v/F(i+1) for i,v in enumerate(a)),F(0))
def int11(a):return sum((F(2)*v/F(i+1) for i,v in enumerate(a) if i%2==0),F(0))
def ip(a,b,d):return d(pmul(a,b))
def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cscale(a,c):return a[0]*c,a[1]*c
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def arctan_iv(x,n):
    s=F(0);v=x
    for j in range(n):
        s+=(v if j%2==0 else -v)/F(2*j+1);v*=x*x
    d=v/F(2*n+1)
    return (s,s+d) if n%2==0 else (s-d,s)
def pi_iv():
    a=arctan_iv(F(1,5),100);b=arctan_iv(F(1,239),35)
    return 16*a[0]-4*b[1],16*a[1]-4*b[0]
def add_iv(a,b):return a[0]+b[0],a[1]+b[1]
def mul_iv(a,b):
    vals=[x*y for x in a for y in b]
    return min(vals),max(vals)
def scale_iv(a,t):return (a[0]*t,a[1]*t) if t>=0 else (a[1]*t,a[0]*t)
def minabs(iv):
    if iv[0]>=0:return iv[0]
    if iv[1]<=0:return -iv[1]
    return F(0)
def display(q,n=28):
    with localcontext() as c:
        c.prec=n+15
        return format(Decimal(q.numerator)/Decimal(q.denominator),f'.{n}g')

def run(p,qr,mr,mz,coeff_path,threshold,raw_witness):
    A2=F(4)/A**2;B2=F(4)/L**2
    RR=pmul([F(1),F(-2),F(1)],cheb(p,[F(-1),F(2)]))
    TR=padd(pmul([F(0),F(1)],pdiff(RR,2)),pscale(pdiff(RR,1),F(2)))
    ZZ=pmul([F(1),F(0),F(-2),F(0),F(1)],cheb(qr,[F(0),F(1)]))
    ZR=ZZ; ZI=pmul(ZZ,[F(0),F(1)])
    ZR2=pdiff(ZR,2); ZI2=pdiff(ZI,2)
    powers=set()
    for j in range(len(RR)): powers.add(2+2*j);powers.add(4+2*j)
    for j in range(len(TR)):powers.add(2+2*j)
    assert all(x in mr for x in powers)
    IR=[2*sum((c*mr[2+2*j][i] for j,c in enumerate(RR)),F(0)) for i in range(12)]
    IT=[2*A2*sum((c*mr[2+2*j][i] for j,c in enumerate(TR)),F(0)) for i in range(12)]
    IC=[2*sum((c*mr[4+2*j][i] for j,c in enumerate(RR)),F(0)) for i in range(12)]
    def integrate_z(p,j):return sum((c*mz[k][j] for k,c in enumerate(p)),F(0))
    J0=[(integrate_z(ZR,j),-integrate_z(ZI,j)) for j in range(10)]
    J2=[(integrate_z(ZR2,j),-integrate_z(ZI2,j)) for j in range(10)]
    d=np.load(coeff_path)
    assert np.array_equal(d['m_orders'],np.arange(-12,14))
    vv=d['E_phi'][12].reshape(12,10)
    cs=(-BETA/(1+DELTA*DELTA),BETA*DELTA/(1+DELTA*DELTA))
    N0=N1=(F(0),F(0))
    for i in range(12):
        for j in range(10):
            coeff=(asq(vv[i,j].real),asq(vv[i,j].imag))
            term0=cadd(cscale(J0[j],IT[i]),cscale(J2[j],B2*IR[i]))
            term1=cadd(cscale(J0[j],IR[i]),cmul(cscale(J0[j],IC[i]),cs))
            N0=cadd(N0,cmul(coeff,term0));N1=cadd(N1,cmul(coeff,term1))
    Rn=ip(RR,RR,int01); Tn=ip(TR,TR,int01); RT=ip(RR,TR,int01)
    Zn=ip(ZR,ZR,int11)+ip(ZI,ZI,int11)
    Z2n=ip(ZR2,ZR2,int11)+ip(ZI2,ZI2,int11)
    ZZ2=ip(ZR,ZR2,int11)+ip(ZI,ZI2,int11)
    d0=A2*A2*Tn*Zn+B2*B2*Rn*Z2n+2*A2*B2*RT*ZZ2
    d1=2*A2*RT*Zn+2*B2*Rn*ZZ2
    d2=Rn*Zn
    pi=pi_iv();k2=(KR**2*pi[0]**2,KR**2*pi[1]**2)
    re=add_iv((N0[0],N0[0]),scale_iv(k2,N1[0]))
    im=add_iv((N0[1],N0[1]),scale_iv(k2,N1[1]))
    D=add_iv(add_iv((d0,d0),scale_iv(k2,d1)),scale_iv(mul_iv(k2,k2),d2))
    assert D[0]>0
    lim=minabs(re)**2+minabs(im)**2
    assert lim>F(threshold)**2*D[1]
    nreF,nimF,denF=[F(x) for x in raw_witness]
    assert minabs(re)>nreF and minabs(im)>nimF and D[1]<denF
    margin=nreF**2+nimF**2-F(threshold)**2*denF
    assert margin>0
    out={'file':coeff_path.name,'file_sha256':sha256(coeff_path.read_bytes()).hexdigest(),
        'test_indices':[p,qr], 'N_re_interval':[display(x) for x in re], 'N_im_interval':[display(x) for x in im],
        'D_interval':[display(x) for x in D],
        'strict_global_lower_bound_V_m':threshold,'approx_lower':float(lim/D[1])**.5,
        'public_exact_rational_witness':{'abs_N_Re_gt':str(nreF),'abs_N_Im_gt':str(nimF),'D_lt':str(denF),'squared_margin':str(margin)},
        'target_V_m':'13/1000000','strict_target_miss_certified':True,'basis':'frozen dyadic SciPy not-a-knot piecewise cubic in radial and axial'}
    print(coeff_path.name,'p,q',p,qr,'N',out['N_re_interval'],out['N_im_interval'],'D',out['D_interval'],'eta lower',out['approx_lower'],'CERT',threshold,flush=True)
    return out

def main():
    t=time.perf_counter();frozen=np.load(ROOT/'R87_FROZEN_CARDINAL_DYADICS.npz')
    mr=cardinal_moments(frozen['rcard_c'],frozen['rn'],A,F(0),F(1),range(2,17,2))
    mz=cardinal_moments(frozen['zcard_c'],frozen['zn'],L/F(2),F(-1),F(1),range(0,8))
    d1=run(0,1,mr,mz,REF/'R86_EXTENSION/R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz','0.00037',('27.82','4.81','5735000000'))
    d2=run(3,0,mr,mz,REF/'R86_EXTENSION/R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz','0.000115',('7.13','6.42','6935000000'))
    obj={'version':'R87','date_kst':'2026-11-06','source':'Original R86 stored arrays + explicit R87 frozen binary64 cardinal splines',
       'basis_sha256':sha256((ROOT/'R87_FROZEN_CARDINAL_DYADICS.npz').read_bytes()).hexdigest(),
       'physical_model':{'a_m':'1/40','L_m':'1/100','beta':'1/2','delta':'3/100','frequency_Hz':30000000000,'c_m_s':299792458},
       'test': 'U_phi=(r/a)(1-r^2/a^2)^2 (1-(2z/L)^2)^2 T_p(2r^2/a^2-1) T_q(2z/L)(1+i*2z/L), with (p,q)=(0,1) and (3,0)',
       'identity':'Use the weak cylindrical m=0 phi-component of original outgoing Maxwell integral equation and exact weighted Cauchy-Schwarz: eta_w >= |N|/sqrt(D), all integrals exact dyadic piecewise polynomial except k^2 bounded by rigorous rational Machin-pi enclosure',
       'certificates':[d1,d2],
       'scope':'Certified LOWER bounds for TWO frozen 26-mode R86-derived spline field lifts; not an upper bound; no false claim of 26-mode accurate continuous numerical solution',
       'elapsed_seconds':round(time.perf_counter()-t,4)}
    (ROOT/'R87_TWO_ARRAYS_EXACT_CERTIFICATE.json').write_text(json.dumps(obj,indent=2)+'\n')
    assert d1['strict_target_miss_certified'] and d2['strict_target_miss_certified']
    print('PASS, runtime',obj['elapsed_seconds'])
if __name__=='__main__':main()
