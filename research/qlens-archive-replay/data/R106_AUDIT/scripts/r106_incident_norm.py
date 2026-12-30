"""Rigorous direct incident-defect norm of the frozen full 26-mode field.
Exact rational Taylor integral of the Cartesian incident plane wave. The
analytic outgoing-operator norm is R105's already replayed <18. The bound
is for the actual stored field, not a spatial sample or a target pass.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys, math, json, hashlib, time
from fractions import Fraction as F
from math import factorial,comb,isqrt,lcm
import numpy as np
sys.set_int_max_str_digits(0)
BASE=Path(__file__).resolve().parents[2]; OUT=BASE/'R106_AUDIT/results'
sys.path.insert(0,str(BASE/'R104_REPLAY/scripts'))
from r104_gram_radiation import gram,CARD,pi_iv
from r87_exact_two_arrays import cardinal_moments
from r106_fast_exact import integerize
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
A=F(1,40);L=F(1,100);delta=F(3,100);f=F(30_000_000_000);c=F(299792458);S=10**15
ZERO=(F(0),F(0)); ip=[(F(1),F(0)),(F(0),F(-1)),(F(-1),F(0)),(F(0),F(1))] # (-i)^n

def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def sc(a,b):return a[0]*b,a[1]*b

def sqrtup(x,scale=S):
 assert x>=0
 n=isqrt((x*scale**2).numerator//(x*scale**2).denominator)+1
 ans=F(n,scale);assert ans*ans>x;return ans

def sqrtlow(x,scale=S):
 n=isqrt((x*scale**2).numerator//(x*scale**2).denominator);ans=F(n,scale);assert ans*ans<=x;return ans

def main():
 t0=time.monotonic();card=np.load(CARD)
 # Angle is physical k_x r cos(phi)+k_z z; DX=3/10, DZ=sqrt(91/100).
 plo,phi=pi_iv();dz0=sqrtlow(F(91,100));dz1=dz0+F(1,S);assert dz0*dz0<=F(91,100)<dz1*dz1
 alo=2*plo*f/c*A*F(3,10);ahi=2*phi*f/c*A*F(3,10)
 blo=2*plo*f/c*L/2*dz0;bhi=2*phi*f/c*L/2*dz1
 alpha=F(round(float(alo)*10**12),10**12);beta=F(round(float(blo)*10**12),10**12)
 # The chosen rational representatives need not round correctly: their exact
 # distance from the enclosing interval is explicitly included below.
 errphase=max(abs(alpha-alo),abs(alpha-ahi))+max(abs(beta-blo),abs(beta-bhi))
 Nr=40;Nz=32
 er=abs(alpha)**(Nr+1)/factorial(Nr+1);ez=abs(beta)**(Nz+1)/factorial(Nz+1)
 err=errphase+er+(1+er)*ez
 assert err<F(1,10**10)
 R=cardinal_moments(card['rcard_c'],card['rcard_x'],A,F(0),F(1),range(3,Nr+4))
 Z=cardinal_moments(card['zcard_c'],card['zcard_x'],L/2,F(-1),F(1),range(Nz+1))
 # Polynomial coefficients of angular Fourier transform of exp(-i alpha t cos phi).
 def coeff(n,l):
  if abs(l)>n or (n-l)%2:return ZERO
  return sc(ip[n%4],alpha**n/F(factorial(n))*F(comb(n,(n+l)//2),2**n))
 # axial polynomial contracted into each spline's moment vector
 zv=[ZERO for _ in range(16)]
 for n in range(Nz+1):
  u=sc(ip[n%4],beta**n/F(factorial(n)))
  zv=[add(v,sc(u,a)) for v,a in zip(zv,Z[n])]
 zi=[integerize([a[j] for a in zv]) for j in (0,1)]
 # y Cartesian component = E_r sin phi + E_phi cos phi.
 radial={}
 for m in range(-12,14):
  for name in ('r','p'):
   rv=[ZERO for _ in range(20)]
   for n in range(Nr+1):
    b1,b2=coeff(n,-m-1),coeff(n,-m+1)
    # (u-u^-1)/(2i) or (u+u^-1)/2
    b=mul(add(b1,sc(b2,-1)),(F(0),F(-1,2))) if name=='r' else sc(add(b1,b2),F(1,2))
    if b!=ZERO:rv=[add(v,sc(b,a)) for v,a in zip(rv,R[n+3])]
   radial[m,name]=[integerize([a[j] for a in rv]) for j in (0,1)]
 print('exact Taylor moments constructed',round(time.monotonic()-t0,2),flush=True)
 def overlap(dat):
  result=ZERO
  for i,m in enumerate(range(-12,14)):
   for name,key in [('r','E_r'),('p','E_phi')]:
    a=dat[key][i];ei=[integerize(np.vectorize(lambda x:F.from_float(float(x)),otypes=[object])(v)) for v in (a.real,a.imag)]
    for j,(rv,rd) in enumerate(radial[m,name]):
     for k,(ev,ed) in enumerate(ei):
      for l,(zv,zd) in enumerate(zi):
       v=F(2*int(rv@ev@zv),rd*ed*zd);power=(j+k+l)%4
       result=add(result,sc(((F(1),F(0)),(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1)))[power],v))
  return result
 # Independent Gaussian quadrature on frozen splines; diagnostic only.
 from r67_vector_26_modes import Problem,K,DX,DZ
 p=Problem(20,16);q,w=leggauss(10)
 def grid(k,lo,hi):
  v=np.r_[lo,k,hi];return ((v[:-1,None]+v[1:,None])/2+np.diff(v)[:,None]*q/2).ravel(),(np.diff(v)[:,None]*w/2).ravel()
 rr,wr=grid(p.rn,0,.025);zz,wz=grid(p.zn,-.005,.005)
 Br=p.rcard(rr);Bz=p.zcard(zz);x=K*DX*rr;phase=np.exp(-1j*K*DZ*zz);wt=4*(rr/.025)**3*wr/.025
 def gauss(dat):
  total=0j
  for j,m in enumerate(range(-12,14)):
   b1=(-1j)**(-m-1)*jv(-m-1,x);b2=(-1j)**(-m+1)*jv(-m+1,x)
   for name,key in [('r','E_r'),('p','E_phi')]:
    ang=(b1-b2)/(2j) if name=='r' else (b1+b2)/2
    total+=np.dot(wt*ang,Br@dat[key][j]@Bz.T@(phase*wz/.01))
  return total
 paths=[BASE/'R104_REPLAY/results/R104_R98_FINAL_26MODE.npz',BASE/'R105_RECONSTRUCTION/results/R105_R100_SEVEN_DISTINCT_UNWEIGHTED.npz',BASE/'R105_RECONSTRUCTION/results/R105_R100_SEVEN_DISTINCT_WEIGHTED.npz']
 records=[]
 for path in paths:
  with np.load(path) as d:dat={k:d[k] for k in ('m_orders','E_r','E_phi','E_z')}
  assert np.array_equal(dat['m_orders'],np.arange(-12,14))
  _,J3=gram(dat,card,3);_,J5=gram(dat,card,5)
  # |Einc|=1, normalized C=wmax*pi*a^2*L/2.
  dot=overlap(dat);num=gauss(dat);check=abs(num-complex(float(dot[0]),float(dot[1])));assert check<1e-8
  En=sqrtup(4*J3);doterr=err*En
  d2=1+4*J3-2*(dot[0]-doterr);assert d2>=0
  defect=sqrtup(d2)
  # wmax ||P||^2 / C = 4 |chi_0|^2 J5 = J5/(1+delta^2).
  material=sqrtup(J5/(1+delta**2));eta=defect+18*material
  old=next(r for r in json.loads((BASE/'R105_RECONSTRUCTION/results/R105_ANTIPERIODIC_MAXWELL_CERTIFICATE.json').read_text())['stored_array_whole_domain_upper_bounds'] if r['field']==path.name)
  assert eta<F(old['eta_upper_exact'])
  rec=dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),J3_upper_exact=str(J3),J5_upper_exact=str(J5),overlap_real_exact_Taylor=str(dot[0]),overlap_imag_exact_Taylor=str(dot[1]),overlap_error_upper_exact=str(doterr),independent_gauss_difference=check,incident_defect_upper_exact=str(defect),incident_defect_upper_V_m=float(defect),weighted_polarization_upper_exact=str(material),weighted_polarization_upper_V_m=float(material),eta_upper_exact=str(eta),eta_upper_V_m=float(eta),R105_eta_upper_V_m=old['eta_upper_V_m'],goal_certified=eta<F(13,10**6))
  records.append(rec);print(path.name, 'd',float(defect),'P',float(material),'eta',float(eta),'gauss check',check,flush=True)
 result=dict(scope='Full cylinder norm upper bound for actual saved fields. No numerical Green action needed; not a target pass.',alpha=str(alpha),beta=str(beta),radial_order=Nr,axial_order=Nz,uniform_phase_error_exact=str(err),uniform_phase_error=float(err),basis_sha256=hashlib.sha256(CARD.read_bytes()).hexdigest(),records=records,elapsed_seconds=round(time.monotonic()-t0,3))
 (OUT/'R106_DIRECT_INCIDENT_NORM_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
 print('PASS',result['elapsed_seconds'],flush=True)
if __name__=='__main__':main()
