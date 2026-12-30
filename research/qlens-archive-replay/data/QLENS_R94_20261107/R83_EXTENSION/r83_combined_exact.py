#!/usr/bin/env python3
"""Rigorous dyadic-coefficient Maxwell PDE-dual certificate for R83 TE0 field.
The 40-combination test is proposed numerically but all final numerator,
denominator, pi and threshold tests use exact fractions and interval bounds.
No statement about all Maxwell residuals' upper bound follows.
"""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from decimal import Decimal,localcontext
import numpy as np, sys,json,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); import r83_fraction_core as r
ARR_PATH=HERE/'R83_TE0_18x12_15MOMENT_REPAIRED.npz'
DATA=HERE/'R83_OPTIMIZED_TEST.npz'

def pretty(x,n=20):
  with localcontext() as c:
    c.prec=n+15
    return format(Decimal(x.numerator)/Decimal(x.denominator),f'.{n}g')

def add2(da,db):
  if len(da)<len(db): da,db=db,da
  for k,v in db.items(): da[k]=da.get(k,Q(0))+v
  return da

def outer(x,y):
  out={}
  for i,u in enumerate(x):
    for j,v in enumerate(y):
      if u and v:out[i,j]=u*v
  return out

def lap(w,A,B):
  z={}
  for (i,j),v in w.items():
    if i>=2:
      z[i-1,j]=z.get((i-1,j),Q(0))+A*i*(i-1)*v  # x Wxx
    if i>=1:
      z[i-1,j]=z.get((i-1,j),Q(0))+2*A*i*v
    if j>=2:
      z[i,j-2]=z.get((i,j-2),Q(0))+B*j*(j-1)*v
  return z

def ip(a,b):
  ans=Q(0)
  for (i,j),v in a.items():
    for (k,l),u in b.items():
      if (j+l)%2==0: ans+=v*u*Q(2,(i+k+1)*(j+l+1))
  return ans

def main():
  t0=time.perf_counter()
  arr=np.load(ARR_PATH)['E_phi']
  frozen=json.loads((HERE/'R83_FROZEN_WITNESS_COEFFICIENTS.json').read_text())
  labels=[(v['p'],v['q']) for v in frozen['coefficients']]
  integer_coeff=[(v['a_int'],v['b_int']) for v in frozen['coefficients']]
  assert labels==[(p,q) for p in range(8) for q in range(5)]
  assert any(abs(i)>0 for z in integer_coeff for i in z)
  N_re=(Q(0),Q(0));N_im=(Q(0),Q(0)); Wre={}; Wim={}
  per=[]
  for (p,q),(aa,bb) in zip(labels,integer_coeff):
    item=r.build(p,q,arr)
    re,im,D=item.pop('_raw_intervals')
    # conj(alpha)*(Nre+iNim)
    N_re=r.r.iadd(N_re,r.r.iadd(r.r.iscale(re,Q(aa)),r.r.iscale(im,Q(bb))))
    N_im=r.r.iadd(N_im,r.r.isub(r.r.iscale(im,Q(aa)),r.r.iscale(re,Q(bb))))
    R=r.r.mul([Q(1),Q(-2),Q(1)],r.r.cheb([Q(-1),Q(2)],p+1)[p])
    Z=r.r.mul([Q(1),Q(0),Q(-2),Q(0),Q(1)],r.r.cheb([Q(0),Q(1)],q+1)[q])
    if aa or bb:
      Wre=add2(Wre, outer(R,r.r.mul(Z,[Q(aa),Q(-bb)])))
      Wim=add2(Wim, outer(R,r.r.mul(Z,[Q(bb),Q(aa)])))
    per.append({'p':p,'q':q,'a_int':int(aa),'b_int':int(bb)})
  A=Q(4)/Q(1,40)**2
  B=Q(4)/Q(1,100)**2
  hre=lap(Wre,A,B); him=lap(Wim,A,B)
  d0=ip(hre,hre)+ip(him,him)
  d1=2*(ip(hre,Wre)+ip(him,Wim))
  d2=ip(Wre,Wre)+ip(Wim,Wim)
  pi=r.r.isub(r.r.iscale(r.r.atan_interval(Q(1,5),100),Q(16)),r.r.iscale(r.r.atan_interval(Q(1,239),35),Q(4)))
  k2=r.r.iscale(r.r.imul(pi,pi),(Q(60_000_000_000,299_792_458))**2)
  D=r.r.iadd(r.r.iadd(r.r.iexact(d0),r.r.iscale(k2,d1)),r.r.iscale(r.r.imul(k2,k2),d2))
  assert D[0]>0
  nr2lo=(min(abs(N_re[0]),abs(N_re[1]))**2 if N_re[0]*N_re[1]>0 else Q(0))+(min(abs(N_im[0]),abs(N_im[1]))**2 if N_im[0]*N_im[1]>0 else Q(0))
  nr2hi=max(abs(N_re[0]),abs(N_re[1]))**2+max(abs(N_im[0]),abs(N_im[1]))**2
  thresholds=[Q(13,10**6),Q(20,10**6),Q(30,10**6),Q(40,10**6),Q(41,10**6),Q(415,10**7)]
  strict=[t for t in thresholds if nr2lo>t*t*D[1]]
  print('strict lower thresholds',strict)
  print('num normalized interval',pretty(nr2lo/D[1]),pretty(nr2hi/D[0]));print('lower estimate',float(nr2lo/D[1])**.5,flush=True)
  print('N_re',pretty(N_re[0]),pretty(N_re[1]), 'N_im',pretty(N_im[0]),pretty(N_im[1]), 'den',pretty(D[0]),pretty(D[1]))
  assert Q(415,10**7) in strict
  assert N_re[0] > Q(17279), 'public numerator floor'
  assert D[1] < Q(172800000000000000), 'public denominator ceiling'
  assert Q(17279)**2 > Q(83,2000000)**2 * Q(172800000000000000), 'public rational witness' 
  # Public small rational witnesses with exact comparisons; conservative ones.
  nrelo=min(N_re); nimlo=min(N_im)
  print('elapsed',time.perf_counter()-t0)
  certificate={
    'version':'R83', 'checker':'r83_combined_exact.py',
    'array_sha256':sha256(ARR_PATH.read_bytes()).hexdigest(),
    'input_array_shape':list(arr.shape),
    'witness':'W*=sum_{p=0..7,q=0..4} alpha_pq (1-x)^2(1-y^2)^2 T_p(2x-1)T_q(y)(1+i*y); alpha entries are exact Gaussian integers saved in coefficients',
    'coefficients_gaussian_integers':per,
    'public_rational_coarse_witness':{'Re_N_gt':'17279','D_lt':'172800000000000000','threshold_gt_V_m':'83/2000000','squared_margin':'959041','asserted_exact':True},
    'N_re_approx_display':[pretty(v,25) for v in N_re],
    'N_im_approx_display':[pretty(v,25) for v in N_im],
    'denominator_L0W_squared_approx_display':[pretty(v,25) for v in D],
    'inequality':'|N|^2 > (83/2000000)^2 * D.upper by exact Fraction',
    'strict_certified_full_weighted_constitutive_residual_gt_V_m':'83/2000000',
    'lower_diagnostic':float(nr2lo/D[1])**.5,
    'original_spec_V_m':'13/1000000',
    'smallest_verification_inputs':'Gaussian integer coefficients; exact dyadic IEEE-754 array; exact rational integral moments; pi enclosure via Machin alternating bounds',
    'conclusion':'R83 finite 15-moment repaired trial FAILS the full continuum residual target by a new 40-dimensional combined Maxwell PDE-dual witness. This is a genuine lower bound, not an upper bound. The exact continuum R80 polynomial construction is unaffected.',
    'is_global_residual_upper_certificate':False,
    'replay_seconds':time.perf_counter()-t0,
  }
  (HERE/'R83_EXACT_COMBINED_WITNESS.json').write_text(json.dumps(certificate,indent=2,ensure_ascii=False)+'\n')
  print('saved JSON')
if __name__=='__main__':main()
