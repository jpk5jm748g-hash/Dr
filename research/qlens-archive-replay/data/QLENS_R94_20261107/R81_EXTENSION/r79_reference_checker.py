#!/usr/bin/env python3
"""R79: exact-rational necessary-condition lower bounds for stored Q-LENS
TE0 candidates. Green-integral-free, uses Maxwell L0 Green identity and
compactly supported axis-smooth polynomial test functions.

All input IEEE-754 double coefficients are converted with Fraction(float),
no quadrature, no sampled residual, no floating-point mathematical step in
certificate. Numerical decimals in the output are DISPLAY ONLY.
"""
from __future__ import annotations
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
import numpy as np

BASE = Path(__file__).resolve().parent
R74 = BASE/'source/R74_TE0_14x10_SOLUTION.npz'
R75 = BASE/'source/R74_TE0_18x12_SOLUTION.npz'

def trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:p.pop()
    return p

def add(p,q):
    r=[Q(0)]*max(len(p),len(q))
    for i,c in enumerate(p):r[i]+=c
    for i,c in enumerate(q):r[i]+=c
    return trim(r)

def scale(p,c):return trim([u*c for u in p])

def mul(p,q):
    r=[Q(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        if u:
            for j,v in enumerate(q):r[i+j]+=u*v
    return trim(r)

def deriv(p,nd=1):
    for _ in range(nd):p=[Q(i)*p[i] for i in range(1,len(p))] or [Q(0)]
    return p

def int01(p):return sum((v/Q(i+1) for i,v in enumerate(p)),Q(0))
def int11(p):return sum((v*Q(2,i+1) for i,v in enumerate(p) if i%2==0),Q(0))
def intp(p,q,d):return d(mul(p,q))

def cheb(z,N):
    p0=[Q(1)];p1=z;out=[p0,p1]
    for _ in range(2,N):out.append(add(scale(mul(z,out[-1]),Q(2)),scale(out[-2],Q(-1))))
    return out[:N]

def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cscale(a,q):return a[0]*q,a[1]*q
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def ci(a):return -a[1],a[0]
def cneg_i(a):return a[1],-a[0]

def atan_interval(x,n):
    assert Q(0)<x<Q(1)
    S=Q(0);t=x
    for j in range(n):
        S+=(Q(1) if j%2==0 else Q(-1))*t/Q(2*j+1)
        t*=x*x
    nextv=t/Q(2*n+1)
    return (S,S+nextv) if n%2==0 else (S-nextv,S)

def iadd(a,b):return a[0]+b[0],a[1]+b[1]
def ineg(a):return -a[1],-a[0]
def isub(a,b):return iadd(a,ineg(b))
def iscale(a,q):return (a[0]*q,a[1]*q) if q>=0 else (a[1]*q,a[0]*q)
def imul(a,b):
    pr=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return min(pr),max(pr)
def iexact(q):return q,q

def compute(path):
    arr=np.load(path)['E_phi']
    nx,ny=arr.shape
    a=Q(1,40);L=Q(1,100);beta=Q(1,2);delta=Q(3,100)
    ux=cheb([Q(-1),Q(2)],nx);vy=cheb([Q(0),Q(1)],ny)
    R=mul([Q(1),Q(-2),Q(1)], cheb([Q(-1),Q(2)],4)[3])
    Z0=[Q(1),Q(0),Q(-2),Q(0),Q(1)]
    Z1=mul(Z0,[Q(0),Q(1)])
    # source equation: Ephi=(r/a) F(x,y), with x=(r/a)^2,y=2z/L.
    # T(F) = 4/a²(x Fxx+2Fx)+4/L² Fyy+k²(1+chi)F.
    A=Q(4)/a**2; B=Q(4)/L**2
    Rw=mul([Q(0),Q(1)],R)
    R2w=mul([Q(0),Q(0),Q(1)],R)
    Z=[Z0,Z1]
    Zi=[[int11(mul(z,v)) for v in vy] for z in Z]
    Zii=[[int11(mul(z,deriv(v,2))) for v in vy] for z in Z]
    ri0=[int01(mul(Rw, add(mul([Q(0),Q(1)],deriv(v,2)),scale(deriv(v),Q(2))))) for v in ux]
    ri1=[int01(mul(Rw,v)) for v in ux]
    ri2=[int01(mul(R2w,v)) for v in ux]
    # chi(x)=-beta*x/(1+i delta); exact rational complex coefficient.
    chi0=(Q(-beta,1)/(1+delta**2), Q(beta,1)*delta/(1+delta**2))
    N0=(Q(0),Q(0));N1=(Q(0),Q(0))
    for i in range(nx):
        for j in range(ny):
            cf=(Q(float(arr[i,j].real)),Q(float(arr[i,j].imag)))
            # complex conjugate of W = R*(Z0-i*Z1), axis/azimuth independent
            bz=(Zi[0][j],-Zi[1][j]);bz2=(Zii[0][j],-Zii[1][j])
            diff=cadd(cscale(bz,A*ri0[i]),cscale(bz2,B*ri1[i]))
            mass=cadd(cscale(bz,ri1[i]),cmul(cscale(bz,ri2[i]),chi0))
            N0=cadd(N0,cmul(cf,diff))
            N1=cadd(N1,cmul(cf,mass))
    # Real coefficient polynomials for LW0,LW1 = H(Wj)+k² Wj.
    Qr=scale(add(mul([Q(0),Q(1)],deriv(R,2)),scale(deriv(R),Q(2))),A)
    d0=Q(0);d1=Q(0);d2=Q(0)
    for z in Z:
        zz=scale(deriv(z,2),B)
        term_r=Qr;term_z=R
        # H = Qr*z + R*zz
        h2=intp(Qr,Qr,int01)*intp(z,z,int11) + Q(2)*intp(Qr,R,int01)*intp(z,zz,int11) + intp(R,R,int01)*intp(zz,zz,int11)
        hc=intp(Qr,R,int01)*intp(z,z,int11) + intp(R,R,int01)*intp(zz,z,int11)
        c2=intp(R,R,int01)*intp(z,z,int11)
        d0+=h2;d1+=Q(2)*hc;d2+=c2
    assert d0>0 and d2>0
    # Exact rational Machin pi enclosure, alternating series with next-term errors.
    pi=isub(iscale(atan_interval(Q(1,5),100),Q(16)),iscale(atan_interval(Q(1,239),35),Q(4)))
    k2=iscale(imul(pi,pi), (Q(2)*Q(30_000_000_000)/Q(299_792_458))**2)
    npart=[iadd(iexact(N0[j]),iscale(k2,N1[j])) for j in (0,1)]
    # both real and imaginary parts positive in this instance, verified exactly
    assert npart[0][0]>0 and npart[1][0]>0
    nabs2=(npart[0][0]**2+npart[1][0]**2,npart[0][1]**2+npart[1][1]**2)
    dden=iadd(iadd(iexact(d0),iscale(k2,d1)),iscale(imul(k2,k2),d2))
    assert dden[0]>0
    eps=Q(13,10**6) # 1.3e-5 target
    witness=nabs2[0]-eps*eps*dden[1]
    assert witness>0
    # stronger rational threshold, chosen conservatively below the certified lower bound
    stronger=Q(169,10**7) if nx==14 else Q(163,10**7) # 1.69e-5, 1.63e-5
    assert nabs2[0]-stronger*stronger*dden[1]>0
    # Small rational decimal witnesses: individually checked without rounding.
    coarse_re,coarse_im=(Q('0.9840410965549'),Q('1.0147177892553')) if nx==14 else (Q('0.9600762461489'),Q('0.9685627520572'))
    coarse_den=Q('6934227006.012')
    assert npart[0][0]>coarse_re and npart[1][0]>coarse_im
    assert dden[1]<coarse_den
    assert coarse_re**2+coarse_im**2 > stronger**2*coarse_den
    lower_display=(float(nabs2[0]/dden[1]))**.5
    def short(q, digits=22):
        from decimal import Decimal,localcontext
        with localcontext() as ctx:
            ctx.prec=digits+10
            return format(Decimal(q.numerator)/Decimal(q.denominator),f'.{digits}g')
    def details(x):
        return [short(x[0]),short(x[1])]
    return {'input_file':path.name,'shape':list(arr.shape),'sha256':sha256(path.read_bytes()).hexdigest(),
      'model':'cylindrical m=0 TE Maxwell with chi=-1/2*x/(1+0.03i), x=r^2/a^2',
      'test':'W=(1-x)^2(1-y^2)^2 T_3(2x-1) (1+i*y), test vector phi=(r/a)W e_phi, zero value and first normal derivative at cylinder boundary',
      'normalization':'eta_w >= abs(int_0^1 int_-1^1 x conj(W) Htilde(F) dy dx) / sqrt(int_0^1 int_-1^1 abs(Ltilde(W))^2 dy dx)',
      'N_re_interval':details(npart[0]),'N_im_interval':details(npart[1]),'norm2_interval':details(dden),
      'simple_rational_witness':{'Re_N_gt':str(coarse_re),'Im_N_gt':str(coarse_im),'D_lt':str(coarse_den),'coarse_squared_comparison_positive':bool(coarse_re**2+coarse_im**2>stronger**2*coarse_den)},
      'nabs2_lower':short(nabs2[0]),'norm2_upper':short(dden[1]),'strict_target_test_witness_Nabs2_minus_eps2norm2':short(witness),
      'strict_target_test_witness_sign':'positive by exact rational comparison',
      'certified_lower_bound_gt_V_m':short(stronger,12),'numeric_lower_diagnostic_V_m':lower_display,
      'pi_interval_width':short(pi[1]-pi[0]),
      'k2_interval_width':short(k2[1]-k2[0]),
      'numerator_parts_const_re_im':[short(v) for v in N0],
      'numerator_parts_k2_re_im':[short(v) for v in N1],
      'denom_d0_d1_d2':[short(v) for v in (d0,d1,d2)],
      'method':'exact Fraction polynomial integrals and exact IEEE-754 dyadic coefficients, interval pi from Machin alternating arctan, all final comparisons on unrounded Fractions',
      'caveat':'lower bound for this fixed m=0 trial only and any full vector 27-mode field sharing the same m=0 coefficient; neither a lower bound for the exact Maxwell solution nor for arbitrary new trials.'}

if __name__=='__main__':
    import time
    t0=time.perf_counter()
    out={'version':'R79','scope':'rigorous Maxwell differential/Green residual handoff; no special Green quadrature','certificates':[compute(R74), compute(R75)]}
    (BASE/'R79_PDE_DUAL_CERTIFICATE.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    for x in out['certificates']:
      print(x['input_file'],x['sha256'], '\n\tN=',x['N_re_interval'],x['N_im_interval'], '\n\tden=',x['norm2_interval'], '\n\tcert_gt=',x['certified_lower_bound_gt_V_m'], 'numeric=',x['numeric_lower_diagnostic_V_m'],flush=True)
    print('Elapsed',time.perf_counter()-t0)
