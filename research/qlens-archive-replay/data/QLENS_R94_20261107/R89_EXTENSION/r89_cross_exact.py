#!/usr/bin/env python3
"""R89: exact-rational incident-minus-spline field norm + certified global residual upper.
Uses the original frozen R86 26-mode arrays and exact R87 cubic-cardinal basis.
The integral of E_h * conjugate E_inc is reduced to Bessel/exp Taylor moments;
all polynomial moments are exact rationals, all tails and parameter input errors
are upper-bounded by rational comparisons. Then combines the R62 static and
remainder bounds separately, preserving the incident/field cancellation.
"""
import sys, hashlib, json, math, time
sys.set_int_max_str_digits(100000)
from pathlib import Path
from fractions import Fraction as F
from math import factorial, isqrt
import numpy as np
ROOT=Path(__file__).resolve().parent
INPUT=ROOT/'inputs' if (ROOT/'inputs').is_dir() else ROOT.parent
sys.path.insert(0,str(INPUT/'R87_EXTENSION'))
from r87_exact_two_arrays import cardinal_moments, pi_iv

A=F(1,40); HALF_L=F(1,200); DELTA=F(3,100); BETA=F(1,2)
FREQ=30_000_000_000; C0=299_792_458
DX=F(3,10)
NR,NZ=12,10
NJ=32; NE=48

def cp(a,b=F(0)): return (a,b)
def trim(q,precision=24):
  den=10**precision; j=(q.numerator*den)//q.denominator
  assert F(j,den)<=q<F(j+1,den)
  def dec(t):
    a=abs(t); return ('-' if t<0 else '')+str(a//den)+'.'+str(a%den).zfill(precision)
  return {'lo_decimal':dec(j),'hi_decimal':dec(j+1),'exact_num_sha256':hashlib.sha256(str(q.numerator).encode()).hexdigest(),'exact_den_sha256':hashlib.sha256(str(q.denominator).encode()).hexdigest()}

def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,f):return(a[0]*f,a[1]*f)
def conj(a):return(a[0],-a[1])
def phase(n):return((F(1),F(0)),(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1)))[n%4]
def parse_dyad(z):return cp(F.from_float(float(z.real)),F.from_float(float(z.imag)))
def roundF(q,decimals):
 den=10**decimals; return F((q.numerator*den*2+q.denominator)//(2*q.denominator),den)

def sqrt91_bracket(prec=45):
 den=10**prec;n=isqrt(91*den*den)
 return F(n,10*den),F(n+1,10*den)

def common_param_bounds():
 pl,pu=pi_iv(); dzl,dzu=sqrt91_bracket()
 kl,khi=2*pl*FREQ/C0,2*pu*FREQ/C0
 blo,bhi=kl*DX*A,khi*DX*A
 klo,khi2=kl*HALF_L*dzl,khi*HALF_L*dzu
 bb=roundF((blo+bhi)/2,24)
 kk=roundF((klo+khi2)/2,24)
 db=max(abs(bb-blo),abs(bhi-bb));dk=max(abs(kk-klo),abs(khi2-kk))
 assert db<F(1,10**22) and dk<F(1,10**22)
 assert 0<bb<F(5) and 0<kk<F(4)
 return bb,kk,db,dk

def tail_j(n, b, N=NJ):
 t=(b/2)**(n+2*N)/F(factorial(N)*factorial(n+N))
 ratio=(b/2)**2/F((N+1)*(n+N+1))
 assert ratio<1
 return t/(1-ratio)

def tail_exp(kappa, N=NE):
 t=kappa**N/F(factorial(N));ratio=kappa/F(N+1)
 assert ratio<1
 return t/(1-ratio)

def bessel_radial_series(jmom,b,n):
 v=[F(0)]*NR
 sign=F(1)
 for ell in range(NJ):
  powx=n+2*ell
  coef=sign*(b/2)**powx/F(factorial(ell)*factorial(n+ell))
  row=jmom[3+powx]
  for i in range(NR):v[i]+=coef*row[i]
  sign=-sign
 return v

def cross_for_file(path,m_orders,radial,axial):
 D=np.load(path); assert np.array_equal(D['m_orders'],m_orders)
 cross=cp(F(0)); Z=axial
 for m_index,m in enumerate(m_orders):
  jminus=radial[abs(int(m)-1)];jplus=radial[abs(int(m)+1)]
  if m-1<0:jminus=[(-1)**abs(m-1)*x for x in jminus]
  if m+1<0:jplus=[(-1)**abs(m+1)*x for x in jplus]
  pminus=conj(phase(int(m)-1));pplus=conj(phase(int(m)+1))
  for field in ('E_r','E_phi'):
   u=D[field][m_index].reshape(NR,NZ)
   for i in range(NR):
    if field=='E_r':
     # conjugate [(A-B)/(2i)] = i/2*(conj A - conj B)
     rd=mul(cp(F(0),F(1,2)),add(scale(pminus,jminus[i]),scale(pplus,-jplus[i])))
    else:rd=scale(add(scale(pminus,jminus[i]),scale(pplus,jplus[i])),F(1,2))
    zi=cp(F(0))
    for j in range(NZ):zi=add(zi,mul(parse_dyad(u[i,j]),Z[j]))
    cross=add(cross,scale(mul(zi,rd),F(2)))
 return cross

def main():
 t0=time.time()
 BB,KK,db,dk=common_param_bounds()
 print('b,kappa',float(BB),float(KK),'errors',float(db),float(dk),flush=True)
 tailJ=max(tail_j(n,BB) for n in range(15));tailE=tail_exp(KK)
 # |J_n| <= 1, |J_n'| <= 1 for real arguments via standard integral representation.
 # For each mode, r/phi components have error at most
 # 2*(db + tailJ + dk + tailE); 26 modes x2 components => weighted norm < 50*(sum).
 ferr=F(50)*(db+dk+tailJ+tailE)
 assert ferr < F(1,10**10)
 print('tails',float(tailJ),float(tailE),'incident mode approximate global norm error',float(ferr),flush=True)
 frozen=np.load(INPUT/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz')
 radial_m=cardinal_moments(frozen['rcard_c'],frozen['rn'],A,F(0),F(1),range(3,3+14+2*(NJ-1)+1))
 axial_m =cardinal_moments(frozen['zcard_c'],frozen['zn'],HALF_L,F(-1),F(1),range(NE))
 radial={n:bessel_radial_series(radial_m,BB,n) for n in range(15)}
 Z=[]
 for j in range(NZ):
  z=cp(F(0))
  for n in range(NE):z=add(z,scale(phase(-n),KK**n/F(factorial(n))*axial_m[n][j]))
  Z.append(z)
 print('series polynomial moments prepared in',round(time.time()-t0,2),'s',flush=True)
 cert=json.loads((INPUT/'R88_EXTENSION/R88_EXACT_GLOBAL_UPPER_CERTIFICATE.json').read_text())
 Merr=F(cert['total_M_abs_error_bound'])
 p_base=INPUT/'R86_EXTENSION'
 # Reuse R62 algebra with exact rational bounds on dynamic and static norms.
 # R62 Schur bound D below is constructed anew from its official rational witnesses.
 pi_lo,pi_hi=pi_iv()
 k_hi=F(628754,1000);wmax=F(50,3)
 l=F(1,200);a=F(1,40);L=F(1,100)
 Rhi=F(16736,10**6);qhi=F(619112,10**6); sqrt26hi=F(509902,100000)
 x=F(1,5)
 Jhi=l*l*sqrt26hi+a*a*(x-x**3/6+F(3,40)*x**5)-l*l
 Dhi=F(51,50)*k_hi*k_hi*wmax*(Jhi/F(8)+F(3,10)*Rhi*Rhi*qhi)
 assert F(540)<Dhi<F(541)
 VV=wmax+Dhi
 print('certified gVg upper: ',float(VV),flush=True)
 results=[]
 for res in cert['results']:
  fname=res['array'];path=p_base/fname
  assert hashlib.sha256(path.read_bytes()).hexdigest()==res['array_sha256']
  orders=np.arange(-12,14)
  co=cross_for_file(path,orders,radial,Z)
  Mhat=F(res['Mhat_binary_rational']);Mhi=Mhat+Merr
  # Even though f is untruncated plane wave, E_h lives only in 26 Fourier modes.
  # |cross exact - cross approx| <= ||E||_w * ferr <= 2*ferr (Mhi<4).
  assert Mhi<F(4)
  distance2hi=F(1)+Mhi-2*(co[0]-F(2)*ferr)
  assert 0<distance2hi<F(1)
  # eta <= sqrt(dist2) + (delta/sqrt(1+delta^2)) * VV * sqrt(Mhi)
  # certify with exact rational independent square roots:
  nr=next(n for n in range(1,100_000) if F(n,100000)**2>distance2hi)
  dh=F(nr,100000)
  qr=next(n for n in range(1,100_0000) if F(n,10000000)**2>DELTA**2/(1+DELTA**2)*Mhi)
  qh=F(qr,10000000)
  upper=dh+VV*qh
  udec=next(n for n in range(10000,300000) if F(n,10000)>upper)
  U=F(udec,10000)
  assert dh**2>distance2hi and qh**2>DELTA**2*Mhi/(1+DELTA**2) and U>dh+VV*qh
  print(fname,'cross',float(co[0]),float(co[1]),'distance<',float(dh),'q<',float(qh),'eta <',float(U),flush=True)
  results.append(dict(array=fname,array_sha256=res['array_sha256'],cross_re_exact_interval=trim(co[0]),cross_im_exact_interval=trim(co[1]),cross_decimal=[float(x) for x in co],Mhat_fraction=str(Mhat),Merr_fraction=str(Merr),distance2_upper_exact_interval=trim(distance2hi),distance2_upper_decimal=float(distance2hi),distance_upper_certified_V_m=str(dh),qnorm_upper_certified=str(qh),eta_upper_certified_V_m=str(U),r88_upper_V_m=res['strict_global_residual_upper_V_per_m'],eta_upper_comparison_margin=str(U-dh-VV*qh)))
 out=dict(version='R89', title='global rigor: partial incident/field cancellation in actual frozen 26-mode numerical arrays',date_kst='2026-11-06',field_model='Same original R86 arrays and R87 exact cardinal bicubic lift',bessel_series_terms=NJ,exp_series_terms=NE,b_rational=str(BB),kappa_rational=str(KK),parameter_max_errors=[str(db),str(dk)],taylor_tails=[str(tailJ),str(tailE)],weighted_incident_taylor_error_norm_lt=str(ferr),dynamic_remainder_weighted_Schur_upper_fraction=str(Dhi),static_full_space_multiplier_weighted_upper_fraction=str(wmax),green_operator_full_weighted_upper_fraction=str(VV),M_error_fraction=str(Merr),results=results,notes='Strict global upper improves R88 but remains much larger than 1e-3 and 1.3e-5 V/m. No numerical Green action certification or sharp acceptance result.',elapsed_s=time.time()-t0)
 (ROOT/'R89_CERTIFIED_GLOBAL_CANCELLATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
 print('R89 PASS elapsed',round(time.time()-t0,2),'s')

if __name__=='__main__':main()
