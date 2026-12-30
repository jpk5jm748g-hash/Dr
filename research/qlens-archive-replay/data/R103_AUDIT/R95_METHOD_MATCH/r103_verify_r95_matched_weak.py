#!/usr/bin/env python3
"""Five-pair independent exact-fraction Maxwell weak audit, never a global upper bound.
Applies inherited R90 divergence-free compactly supported polynomial witnesses
and binary64 cardinal integrals to the NEW 20x16 fields; no sampled Green integral.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,math,json,time
from fractions import Fraction as F
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))
DATA=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'))
R94=ROOT/'QLENS_R94_20261107'
R101=ROOT/'R101_REEXECUTION'
RB=ROOT/'REBUILT_NONORIGINAL'
sys.path[:0]=[str(R94/'R90_EXTENSION'),str(R94/'R87_EXTENSION'),str(R94/'R94_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv
from r94_two_witness_exact_lite import calc

FILES=[ROOT/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_5500_Q4_PHI96_26MODE_20x16_RECREATED.npz']
CARD=R94/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'

def floor_micro(q):
  if q<=0:return 0
  u=q*10**12
  f=math.isqrt(u.numerator//u.denominator)
  return max(0,f-1)

def main():
  start=time.perf_counter()
  c=np.load(CARD,allow_pickle=False)
  mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),range(2,55))
  mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),range(0,21))
  pi=pi_iv();kf=F(60_000_000_000,299_792_458)
  k2=(kf*kf*pi[0]*pi[0],kf*kf*pi[1]*pi[1]);records=[]
  for path in FILES:
    assert path.is_file(),path
    dat=np.load(path,allow_pickle=False)
    assert np.array_equal(dat['m_orders'],np.arange(-12,14))
    assert all(dat[key].shape==(26,20,16) for key in ('E_r','E_phi','E_z'))
    assert all(np.array_equal(dat[key][12-s],sgn*dat[key][12+s]) for s in range(1,13)
       for key,sgn in [('E_r',-1),('E_phi',1),('E_z',-1)])
    sqsum=0; per=[]
    for s in range(2,7):
      which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s<=3 else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'
      p=t.exact_test(t.WITNESSES[which])
      tests=[('base_P',p),('independent_x2P',t.poly_x(t.poly_x(p)))]
      for name,P in tests:
        re,im,den,sqlo,squp=calc(dat,mr,mz,s,P,k2)
        assert den[0]>0
        low=F(sqlo,1)/den[1]
        micro=floor_micro(low)
        assert low>F(micro,10**6)**2
        pass_target=low>F(13,10**6)**2
        per.append({'m_positive':s,'witness':name,'rigorous_lower_microV_per_m':micro,
          'strict_microV_bound_verified':True,'single_positive_mode_beyond_target':pass_target,
          'decimal_diagnostic_eta_lower':math.sqrt(float(low))})
        if name=='independent_x2P':sqsum+=micro*micro
        print(path.name,'m',s,name,'rigorous >',micro,'µV/m',flush=True)
    # Positive modes are orthogonal, so count only the five positive components,
    # not negative counterparts unless their exact identity is independently proved.
    lower=max(0,math.isqrt(sqsum)-1)
    assert sqsum>lower**2
    record={'new_file':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
      'original_R100_arrays':False,'exact_fraction_spline_moments':True,
      'pi_interval_rational':True,'positive_only_independent_modal_square_sum_microV2':sqsum,
      'strict_global_eta_lower_V_m':str(F(lower,10**6)),
      'global_acceptance_target_V_m':str(F(13,10**6)),
      'global_target_ruled_out':sqsum>13*13,
      'all_neg_mode_parities_verified':True,'per_mode_tests':per}
    records.append(record)
  res={'method':'Exact finite-spline cardinal moment integration, R90 physical Maxwell weak identity',
       'cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
       'number_new_arrays_checked':len(records),'outputs':records,
       'no_finite_sample_global_upper_inference':True,
       'execution_seconds':time.perf_counter()-start}
  (ROOT/'R103_AUDIT/R95_METHOD_MATCH/R103_R95_METHOD_MATCH_EXACT_WEAK_FIVE_MODE.json').write_text(json.dumps(res,indent=2)+'\n')
  print('PASS multi-modal exact',len(records),'fields',flush=True)
if __name__=='__main__':main()
