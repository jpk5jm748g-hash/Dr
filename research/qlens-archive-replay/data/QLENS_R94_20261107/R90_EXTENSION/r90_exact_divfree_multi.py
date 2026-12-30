#!/usr/bin/env python3
"""Exact Fraction-only R90 dual witnesses for full outgoing Maxwell residual.

Checks original frozen binary64 spline coefficients without any Green quadrature.
Two-mode divergence-free compact-support tests prove residual >= threshold
for each of the unmodified R86 collocation / LSQ arrays. All integration
is exact rational polynomial integration; k^2 enclosed via Machin pi bracket.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,json,hashlib,time
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'R87_EXTENSION'))
from r87_exact_two_arrays import (asq,cardinal_moments,padd,pscale,pmul,pdiff,cheb,
  pi_iv,add_iv,scale_iv,mul_iv,minabs,display)
A=F(1,40); L=F(1,100); BETA=F(1,2);DELTA=F(3,100); KR=F(60_000_000_000,299_792_458)
A2=F(4)/A**2; B2=F(4)/L**2
Z=(F(0),F(0)); ONE=(F(1),F(0)); I=(F(0),F(1))

# Witness coefficients are fixed rational numbers, generated via independent
# noncertifying floating point search and frozen here, not optimized at replay.
WITNESSES={
 'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz':{
  'abs_mode':2,'per_mode_lower':F(75,100000), 'global_lower':F(105,100000),
  'public_abs_ReN_lower':F(28), 'public_D_upper':F(1_360_000_000),
  'original_r86_sha256':'b184e5e696af04f68a3baf1783e5bf76cbbac33b8b7044f36928920444f1965c',
  'terms':[((2,0),7035,-390),((0,0),4883,-2804),((1,0),9379,-3468),
           ((3,0),3156,475),((4,0),611,173),((2,1),-1340,1420),
           ((0,1),899,-802),((3,1),-744,753)]},
 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz':{
  'abs_mode':4,'per_mode_lower':F(78,100000), 'global_lower':F(110,100000),
  'public_abs_ReN_lower':F(84,5), 'public_D_upper':F(448_000_000),
  'original_r86_sha256':'abcb57af836786dfc847c866201693bc0b6d762e7b26d20153518b3ff9db95ca',
  'terms':[((1,0),-3038,-7076),((0,0),-1773,-4165),((2,0),-1605,-3534),
           ((3,0),-577,-934),((1,1),9033,-4290),((0,1),7091,-3400),
           ((2,1),5295,-2647)]}
}

def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cneg(a):return -a[0],-a[1]
def cconj(a):return a[0],-a[1]
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cscale(a,v):return a[0]*v,a[1]*v

def poly_add(a,b):
    d=a.copy()
    for power,c in b.items():d[power]=cadd(d.get(power,Z),c)
    return {k:v for k,v in d.items() if v!=Z}
def poly_scale(a,c):return {k:cmul(v,c) for k,v in a.items() if cmul(v,c)!=Z}
def poly_dx(a):return {(p-1,q):cscale(v,p) for (p,q),v in a.items() if p>0}
def poly_dy(a,n=1):
    for _ in range(n):a={(p,q-1):cscale(v,q) for (p,q),v in a.items() if q>0}
    return a
def poly_x(a):return {(p+1,q):v for (p,q),v in a.items()}


def exact_test(test):
    p2={}
    for (p,q),cr,ci in test['terms']:
       R=pmul([F(1),F(-3),F(3),F(-1)],cheb(p,[F(-1),F(2)]))
       Y=pmul([F(1),F(0),F(-3),F(0),F(3),F(0),F(-1)],cheb(q,[F(0),F(1)]))
       weight=(F(cr,10000),F(ci,10000))
       g={(i,j):cscale(weight,u*v) for i,u in enumerate(R) for j,v in enumerate(Y) if u*v}
       p2=poly_add(p2,g)
    return p2

def poly_inner(a,b,s):
    # <a,b>_(x^(s-2)) = int dx dy x^(s-2) a conj(b), integrals exact.
    acc=Z
    for (p,q),ac in a.items():
     for (r,l),bc in b.items():
       if (q+l)%2:continue
       val=F(2,(s-1+p+r)*(q+l+1))
       acc=cadd(acc,cscale(cmul(ac,cconj(bc)),val))
    return acc


def strictreal(z):
    assert z[1]==0
    return z[0]

def poly_components(P,s):
    H0=poly_add(poly_scale(poly_add(poly_x(poly_dx(poly_dx(P))),poly_scale(poly_dx(P),(F(s+1),F(0)))),(A2,F(0))),
                poly_scale(poly_dy(P,2),(B2,F(0))))
    K0=poly_add(poly_scale(H0,(F(s),F(0))),poly_scale(poly_x(poly_dx(H0)),(F(2),F(0))))
    K1=poly_add(poly_scale(P,(F(s),F(0))),poly_scale(poly_x(poly_dx(P)),(F(2),F(0))))
    return H0,K0,K1


def exact_D(P,H0,K0,K1,s):
    d0=strictreal(cadd(cscale(poly_inner(H0,H0,s),s*s),poly_inner(K0,K0,s)))
    cross=cadd(cscale(poly_inner(H0,P,s),s*s),poly_inner(K0,K1,s))
    d1=2*cross[0]
    d2=strictreal(cadd(cscale(poly_inner(P,P,s),s*s),poly_inner(K1,K1,s)))
    assert d0>0 and d2>0
    return d0,d1,d2


def exact_N(data,m,P,H0,K0,K1,mr,mz):
    s=abs(m);orders=data['m_orders'];assert np.array_equal(orders,np.arange(-12,14)); idx=m+12
    er=data['E_r'][idx].reshape(12,10);ep=data['E_phi'][idx].reshape(12,10)
    cr=np.empty((12,10),object);cp=np.empty((12,10),object)
    for i in range(12):
     for j in range(10):
        cr[i,j]=(asq(er[i,j].real),asq(er[i,j].imag))
        cp[i,j]=(asq(ep[i,j].real),asq(ep[i,j].imag))
    @lru_cache(None)
    def field_moment(which,p,q,chi_power):
       a=cr if which=='r' else cp
       rm=mr[s+2*p+chi_power]
       zm=mz[q]
       tot=Z
       for i in range(12):
        for j in range(10):
         val=2*rm[i]*zm[j]
         if val:tot=cadd(tot,cscale(a[i,j],val))
       return tot
    cchi=(-BETA/(1+DELTA*DELTA),BETA*DELTA/(1+DELTA*DELTA))
    nim=(F(0),F(-m)); phi=(F(-1),F(0))
    n0=n1=Z
    for (p,q),v in H0.items(): n0=cadd(n0,cmul(cmul(nim,cconj(v)),field_moment('r',p,q,0)))
    for (p,q),v in K0.items(): n0=cadd(n0,cmul(cmul(phi,cconj(v)),field_moment('p',p,q,0)))
    for (p,q),v in P.items():
       wt=cmul(nim,cconj(v))
       n1=cadd(n1,cmul(wt,field_moment('r',p,q,0)))
       n1=cadd(n1,cmul(cmul(wt,cchi),field_moment('r',p,q,2)))
    for (p,q),v in K1.items():
       wt=cmul(phi,cconj(v))
       n1=cadd(n1,cmul(wt,field_moment('p',p,q,0)))
       n1=cadd(n1,cmul(cmul(wt,cchi),field_moment('p',p,q,2)))
    return n0,n1


def chk_int(a,b,thr):
    x=minabs(a)**2+minabs(b)**2
    return x>thr

def run():
    start=time.perf_counter()
    frozenpath=ROOT/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz'
    assert hashlib.sha256(frozenpath.read_bytes()).hexdigest()=='a6daf4dd32362880e891ee8534ab42ebf6b2fa12f0b7728531ab060a396b9782'
    fr=np.load(frozenpath)
    maxpower=26
    mr=cardinal_moments(fr['rcard_c'],fr['rn'],A,F(0),F(1),range(2,maxpower+1,2))
    mz=cardinal_moments(fr['zcard_c'],fr['zn'],L/2,F(-1),F(1),range(0,9))
    pi=pi_iv();k2=(KR**2*pi[0]**2,KR**2*pi[1]**2)
    records=[]
    for file,test in WITNESSES.items():
        s=test['abs_mode'];P=exact_test(test);H0,K0,K1=poly_components(P,s)
        D=exact_D(P,H0,K0,K1,s)
        div=add_iv(add_iv((D[0],D[0]),scale_iv(k2,D[1])),scale_iv(mul_iv(k2,k2),D[2]))
        assert div[0]>0
        data_path=ROOT/'R86_EXTENSION'/file
        assert hashlib.sha256(data_path.read_bytes()).hexdigest()==test['original_r86_sha256'],file
        results=[]
        for m in (s,-s):
           n0,n1=exact_N(np.load(data_path),m,P,H0,K0,K1,mr,mz)
           nr=add_iv((n0[0],n0[0]),scale_iv(k2,n1[0]))
           ni=add_iv((n0[1],n0[1]),scale_iv(k2,n1[1]))
           assert chk_int(nr,ni,test['per_mode_lower']**2*div[1]),f'cert fails {file} {m}'
           assert minabs(nr)>test['public_abs_ReN_lower']
           assert div[1]<test['public_D_upper']
           assert test['public_abs_ReN_lower']**2>test['per_mode_lower']**2*test['public_D_upper']
           val=float((minabs(nr)**2+minabs(ni)**2)/div[1])**.5
           result={'m':m,'N_re_interval':[display(t,36) for t in nr], 'N_im_interval':[display(t,36) for t in ni],
               'D_interval':[display(t,36) for t in div], 'certified_individual_lower_strict':str(test['per_mode_lower']),
               'diagnostic_from_exact_ratio':val}
           results.append(result)
           print(file, 'm',m,'|N|', (float(nr[0])**2+float(ni[0])**2)**.5,'D',float(div[1]), 'eta>',val,flush=True)
        assert 2*test['per_mode_lower']**2>test['global_lower']**2
        assert test['global_lower']>F(1,1000)
        records.append({'file':file,'file_sha256':hashlib.sha256(data_path.read_bytes()).hexdigest(),
          'test_polynomial_terms':[(list(idx),u,v) for idx,u,v in test['terms']],
          'abs_mode':s,'test_polynomial_num_terms':len(P),'D0_D1_D2':[display(t,50) for t in D],
          'individual_mode_witnesses':results, 'global_strict_lower_V_m':str(test['global_lower']),
          'public_rational_witness':{'abs_ReN_gt':str(test['public_abs_ReN_lower']),'D_lt':str(test['public_D_upper']),
           'per_mode_eta_gt':str(test['per_mode_lower']),
           'squared_margin':str(test['public_abs_ReN_lower']**2-test['per_mode_lower']**2*test['public_D_upper'])},
          'proof':'The angular m and -m residual components are orthogonal. Each is bounded below by its own divergence-free weak test. Hence eta_w^2 >= eta_m^2+eta_-m^2 >2*per_mode_lower^2 > global_lower^2.',
          'full_model_target_1e-3_certified_failure':True})
    output={'version':'R90','date_kst':'2026-11-06','basis_sha256':hashlib.sha256(frozenpath.read_bytes()).hexdigest(),
      'geometry':{'radius_m':'1/40','height_m':'1/100','beta':'1/2','delta':'3/100','k':'(60000000000*pi)/299792458'},
      'test_definition':'psi_m = (r/a)^|m| exp(i*m*phi) P_m(x,y), U_m=a curl(psi_m e_z), P=(1-x)^3(1-y^2)^3 sum(c_pq T_p(2x-1)T_q(y)); r/a=t, x=t^2, y=2z/L',
      'weak_maxwell_identity':'For full outgoing Maxwell rho=Einc+V(chi E)-E, divergence-free U vanishing with first derivatives on boundary gives eta_w >= abs(N_m)/sqrt(D_m). N_m=2 int_0^1 dt int_-1^1 dy t^|m| {E_r conj(i*m*H)-E_phi conj(K)+k^2 chi(t)[E_r conj(i*m*P)-E_phi conj(K1)]}. D_m=int_0^1 dx int_-1^1 dy x^(|m|-2)[m^2 |H|^2+|K|^2]. H= A2*(x Pxx+(|m|+1)Px)+B2 Pyy+k^2 P; K=|m| H+2x Hx; K1=|m| P+2x Px. Susceptibility chi is NOT conjugated.',
      'pi_iv':[display(x,55) for x in pi], 'k2_iv':[display(x,55) for x in k2], 'certifications':records,
      'scope':'Exact lower certificates for two unmodified R86 26-mode spline reconstructions, no claim for new 26-mode continuum approximation, no measured device',
      'elapsed_s':round(time.perf_counter()-start,3)}
    out=HERE/'R90_EXACT_DIVERGENCE_FREE_MULTI_CERTIFICATE.json'
    out.write_text(json.dumps(output,indent=2)+'\n')
    print('PASS R90 all tests',out, 'elapsed',round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':run()
