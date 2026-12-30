#!/usr/bin/env python3
"""R72: exact rational optical-theorem dual certificate for the SAVED R67 m=0
azimuthal test polarization. No singular Green quadrature is used.
Polynomial source and far-field moments use exact dyadic frozen spline coefficients.
Uniform Taylor errors and rational physical parameter error bounded separately.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
from functools import lru_cache
import sys,time,json,hashlib
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import r71_exact_exterior_static as B
W=Path(__file__).resolve().parent
M=int(os.environ.get('JMAX','34')); LMAX=int(os.environ.get('LMAX','28'))
a=F(1,40); h=F(1,200); length=2*h; beta=F(1,2); delta=F(3,100)
# decimal pi and sqrt(91)/10 surrogates, certified via Machin arctan and integer squaring
pi0=F(314159265358979323846,10**20)
d0=F(isqrt(91*10**40),10**21)
k0=F(60_000_000_000,299792458)*pi0
alpha=k0*F(3,10); b=k0*d0
CARD=B.n; E=B.E['E_phi'][0].reshape((10,8));
N=10; Z=8

def atan_bounds(q,n=22):
 s=sum(((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
 e=F(1,(2*n+1)*q**(2*n+1))
 return (s,s+e) if n%2==0 else(s-e,s)
pa=atan_bounds(5,22);pb=atan_bounds(239,22)
pilo=16*pa[0]-4*pb[1];pihi=16*pa[1]-4*pb[0]
assert pilo<pi0+F(1,10**20) and pi0<pihi+F(1,10**20)
assert d0**2<F(91,100)<(d0+F(1,10**20))**2
# |k - k0|<3e-18, |d-d0|<1e-20, |k*d - k0*d0| <1e-17
assert (F(60_000_000_000,299792458)*max(abs(pi0-pilo),abs(pihi-pi0)))<F(3,10**18)
assert (F(60_000_000_000,299792458)*pihi) < 630

# Recheck provenance of the exact frozen binary64 arrays and the conservative |P_m0|<1 bound.
basecert=json.loads((W/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json').read_text())
assert hashlib.sha256((W/'R70_FROZEN_R67_ALL_MODES.npz').read_bytes()).hexdigest()==basecert['source_sha256']
assert hashlib.sha256((W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz').read_bytes()).hexdigest()==basecert['cardinal_basis_sha256']
assert F(basecert['rows'][0]['P'])<1
CHI=B.C_CHI

def cadd(x,y):return(x[0]+y[0],x[1]+y[1])
def cscale(x,f):return(x[0]*f,x[1]*f)
def cmul(x,y):return(x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def cconj(x):return(x[0],-x[1])
def ctimes_i(x):return(-x[1],x[0])

def exact_gram(knots, coeff, low, high, power):
 segments=B.segment_coeffs(knots,coeff,low,high)
 num=coeff.shape[2]
 gram=[[F(0) for _ in range(num)] for __ in range(num)]
 cf=np.empty(coeff.shape,dtype=object)
 for key in np.ndindex(coeff.shape):cf[key]=B.f(coeff[key])
 for lo,hi,anchor,idx in segments:
  moments=[]
  for degree in range(7):
   moments.append(sum((F(comb(degree,t))*(-anchor)**(degree-t)*(hi**(power+t+1)-lo**(power+t+1))/F(power+t+1) for t in range(degree+1)),F(0)))
  bs=[[cf[3-deg,idx,i] for deg in range(4)] for i in range(num)]
  for i in range(num):
   for j in range(i,num):
    v=sum((bs[i][p]*bs[j][q]*moments[p+q] for p in range(4) for q in range(4)),F(0))
    gram[i][j]+=v
    if i!=j:gram[j][i]+=v
 return gram

def compute_j():
 gr=exact_gram(CARD['r_knots'],CARD['r_card_coeff'],F(0),a,3)
 gz=exact_gram(CARD['z_knots'],CARD['z_card_coeff'],-h,h,0)
 es=[[B.pair(E[i,j]) for j in range(8)] for i in range(10)]
 # S_ik=conj(E_i)^T Gz E_k
 con=[[(F(0),F(0)) for k in range(10)] for i in range(10)]
 for i in range(10):
  for k in range(10):
   t=(F(0),F(0))
   for j in range(8):
    for l in range(8):
     t=cadd(t,cscale(cmul(cconj(es[i][j]),es[k][l]),gz[j][l]))
   con[i][k]=t
 ss=sum((gr[i][k]*con[i][k][0] for i in range(10) for k in range(10)),F(0))
 imag=sum((gr[i][k]*con[i][k][1] for i in range(10) for k in range(10)),F(0))
 assert imag==0 and ss>0
 D=2*pi0*(beta*delta)/(1+delta**2)/a**2*ss
 return D,ss

def cmoment_collection():
 es=[[B.pair(E[i,j]) for j in range(8)] for i in range(10)]
 powers_r=[2*j+4 for j in range(M+1)]
 powers_z=list(range(LMAX+1))
 rm=B.basis_moments(CARD['r_knots'],CARD['r_card_coeff'],F(0),a,powers_r)
 zm=B.basis_moments(CARD['z_knots'],CARD['z_card_coeff'],-h,h,powers_z)
 out={}
 for j,p in enumerate(powers_r):
  for l in powers_z:
   re=sum((rm[p][i]*zm[l][t]*es[i][t][0] for i in range(10) for t in range(8)),F(0))
   im=sum((rm[p][i]*zm[l][t]*es[i][t][1] for i in range(10) for t in range(8)),F(0))
   out[(j,l)]=cmul(CHI,(re,im))
 return out

def compute_source(mom):
 # cross=<P,Einc> ; E_inc,phi,0 = i J_1(k*(3/10)*r) exp(ik*d*z).
 # m0 integrated over phi with factor 2*pi
 cj=[F((-1)**j,2**(2*j+1)*factorial(j)*factorial(j+1))*alpha**(2*j+1) for j in range(M+1)]
 cl=[F(1,factorial(l))*b**l for l in range(LMAX+1)]
 out=(F(0),F(0))
 for j in range(M+1):
  for l in range(LMAX+1):
   v=cconj(mom[(j,l)])
   v= ctimes_i(v) if l%4==0 else (cscale(v,-1) if l%4==1 else(cscale(ctimes_i(v),-1) if l%4==2 else v))
   # i^(l+1): when l=0 -> i, l=1 -> -1, l=2 -> -i, l=3 -> 1
   out=cadd(out,cscale(v,cj[j]*cl[l]))
 return cscale(out,2*pi0)

def compute_farfield(mom):
 # f(mu) = sqrt(1-mu^2) Q(mu)
 # Q(mu) = sum (-1)^j (k/2)^(2j+1)/(j!(j+1)!)*(-ik)^l/l! *(1-mu^2)^j mu^l * M[j,l]
 degree=2*M+LMAX
 qre=[F(0) for _ in range(degree+1)]
 qim=[F(0) for _ in range(degree+1)]
 jcoeff=[F((-1)**j,2**(2*j+1)*factorial(j)*factorial(j+1))*k0**(2*j+1) for j in range(M+1)]
 lcoeff=[F(1,factorial(l))*k0**l for l in range(LMAX+1)]
 for j in range(M+1):
  # sum over l once then expand (1-mu^2)^j
  for l in range(LMAX+1):
   v=mom[(j,l)]
   if l%4==1:v=cscale(ctimes_i(v),-1)
   elif l%4==2:v=cscale(v,-1)
   elif l%4==3:v=ctimes_i(v)
   scale0=jcoeff[j]*lcoeff[l]
   for t in range(j+1):
    idx=l+2*t
    coeff=scale0*((-1)**t)*comb(j,t)
    qre[idx]+=coeff*v[0]
    qim[idx]+=coeff*v[1]
  if j%7==0:print('q row',j,'/',M,flush=True)
 # Certify a fixed-point reduction of each EXACT rational Taylor coefficient.
 # Avoids monstrous denominators during 9,409 pair multiplications.
 scale=10**80
 ure=[int(v*scale) for v in qre] # toward zero: strictly < 1/scale per coefficient
 uim=[int(v*scale) for v in qim]
 Nq=len(qre)
 epsilon=F(2*Nq,scale)  # |Q-Qround| <= sum(|dr|+|di|) <2*Nq/scale for |mu|<=1
 coeff_bound=F(sum(abs(v) for v in ure)+sum(abs(v) for v in uim),scale)
 # weighted polynomial L2 via EXACT integer moments; no floating cancellation.
 rr=F(0)
 for i in range(Nq):
  for j in range(i,Nq):
   t=i+j
   if t&1:continue
   v=ure[i]*ure[j]+uim[i]*uim[j]
   rr+=F((4 if i==j else 8)*v,(t+1)*(t+3)*scale*scale)
 assert rr>0
 # k<630 and pi<4: rigorous error in pi*k^3/2 times integral.
 rounding_error=F(4*630**3,2)*2*(2*coeff_bound*epsilon+epsilon*epsilon)
 print('rounded Gram integral',float(rr),'coeff l1 bound',float(coeff_bound),'rounding error',float(rounding_error),flush=True)
 return pi0*k0**3*rr/2,rr,rounding_error


def cap(num):
 # exact float output only for display, not proof
 return float(num)

def main():
 tic=time.time()
 print('Start rational R72 J',M,'L',LMAX,flush=True)
 D,J=compute_j(); print('D exact',cap(D),'sec',time.time()-tic,flush=True)
 mom=cmoment_collection(); print('M moments',len(mom),'sec',time.time()-tic,flush=True)
 cross=compute_source(mom); print('Cross exact',float(cross[0]),float(cross[1]),'sec',time.time()-tic,flush=True)
 emission,rr,rounding_err=compute_farfield(mom); print('Emission exact',cap(emission),'sec',time.time()-tic,flush=True)
 imres=-D-cross[1]-emission
 C=pi0*a*a*length*beta/(2*delta)
 eta=(float(imres)**2/(float(C)*float(D)))**.5
 print('R72 EXACT RATIONAL POLY', 'Imres',float(imres),'eta lower (uncorrected)',eta,'sec',time.time()-tic,flush=True)
 # uniform truncation bound in rational arithmetic using k<630 and a<=1/40, h<=1/200
 # J_1 Taylor j=M+1 first omitted, |t|/2 <= 8, ratio of successive after this <= 64/((M+2)*(M+3)).
 q=F(64,(M+2)*(M+3));assert q<1
 rj=F(8**(2*M+3),factorial(M+1)*factorial(M+2))/(1-q)
 re=F(63,20)**(LMAX+1)/factorial(LMAX+1)
 eps=rj+re*(1+rj)
 # |P|<1 V/m (R70 exact single-m0 Bernstein). 2D measure V=a^2*L/2
 V=a*a*length/2
 # |f-fN|<=V eps; |f|<=V, |fN|<=V(1+eps), |Im emissionerr|<= (pi*k3/2) * 2*V^2*(2+eps)*eps
 # use pi <4 and k<630
 emission_err=F(4*630**3,2)*2*V*V*(2+eps)*eps
 source_err=8*V*eps
 # parameter approximation conservative: optical scalar total error <1e-17 from |k-k0|<3e-18, |d-d0|<1e-20, |pi-pi0|<1e-20.
 # Uses |J1|<=1 and |J1'|<=1 and |exp(it)-exp(is)|<=|t-s|, and k<630, P<=1.
 dk=F(3,10**18);dd=F(1,10**20);dpi=F(1,10**20)
 shift_inc=dk*F(3,10)*a+(dk+630*dd)*h
 param_source=8*V*shift_inc+2*dpi*V
 shift_f=(a+h)*dk
 param_emission=F(4*630**3,2)*2*V*V*(2+shift_f)*shift_f+V*V*(dpi*630**3+4*3*630**2*dk)
 # D=pi*(exact rational), so its pi-parameter difference is explicit.
 param_D=D*dpi/(pi0-dpi)
 error=emission_err+source_err+param_source+param_emission+rounding_err+param_D
 assert error<F(1,10**15)
 Jupper=abs(imres)+error
 Jlower=abs(imres)-error
 assert Jlower>0
 # epsilon target: normalized >=1e-5 iff Jlower^2 > 1e-10*Ctrue*Dtrue
 # C,D increase with pi, and pi0 approximate; Ctrue*Dtrue <= C0*D0*(1+1e-19)^2
 Cdup=C*(1+F(1,10**19));Ddup=D*(1+F(1,10**19))
 accepted=(Jlower*Jlower>F(1,10**10)*Cdup*Ddup)
 assert accepted
 assert Jlower>F(15908,10**15)
 assert Cdup*Ddup<F(1216,10**9)**2
 assert Jlower*Jlower>F(13,10**6)**2*Cdup*Ddup
 out={
 'claim':'Certified strict lower bound on physical global weighted constitutive residual of SAVED 27-mode R67 least-squares electric field, using only m=0 azimuthal dual optical identity; no singular Green quadrature',
 'domain':'exact original finite cylinder, outgoing Maxwell, beta=1/2, delta=0.03, f=30GHz, 27 saved modes',
 'bounds_analytic':{'polynomial_bessel_J':M,'polynomial_exponential_L':LMAX,'J1_remainder_upper':str(rj),'exponential_remainder_upper':str(re),'optical_polarization_tail_upper':str(emission_err),'fixed_point_polynomial_rounding_upper':str(rounding_err),'source_tail_upper':str(source_err),'parameter_emission_upper':str(param_emission),'parameter_source_upper':str(param_source),'parameter_D_upper':str(param_D),'total_strict_error_upper':str(error)},
 'results':{'dual_Im_residual_central':float(imres),'dual_abs_lower_bound':float(Jlower),'normalized_eta_lower_nominal':eta,'certified_eta_strict_lower_V_m':1.3e-5,'target_eta_V_m':1e-5,'test_denominator_sqrt_C_D_nominal':(float(C)*float(D))**.5,'strict_inequality_proven':accepted,'uniform_gap_positive_exact_comparison':accepted,'gap_approx':float(Jlower*Jlower-F(1,10**10)*Cdup*Ddup),'D_normPw_squared':float(D),'cross_Imag':float(cross[1]),'emission_imag':float(emission),'D_absorption':float(-D)},
 'frozen_input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [W/'R70_FROZEN_R67_ALL_MODES.npz',W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz']},
 'limitations':'This lower bound proves SAVED executed field fails to meet target. It does not refute exact continuum 27-mode theorem. Energy identity assumes exp(-iwt), outgoing Green exp(ikR)/4piR.',
 'runtime_s':time.time()-tic}
 (W/'R72_OPTICAL_GLOBAL_RESIDUAL_CERTIFICATE.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
 print('CERTIFIED strict eta >1e-5',accepted,'error',float(error),'lower',float(Jlower),'sec',time.time()-tic,flush=True)

if __name__=='__main__':main()
