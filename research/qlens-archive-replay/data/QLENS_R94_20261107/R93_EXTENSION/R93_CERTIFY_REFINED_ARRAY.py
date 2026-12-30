#!/usr/bin/env python3
"""R93: exact-rational lower certificate for refined numerical 20x16 R93 spatial NPZ.

No numerical Maxwell convolution is used. Exact dyadic spline moments,
fixed R90 divergence-free test polynomials, rational pi enclosure.
Validates R91's parity precisely; proves global > 0.000522 V/m.
"""
import sys, json, hashlib, os, time, math
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction as F
import numpy as np
BASE=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(BASE/'R90_EXTENSION'),str(BASE/'R87_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv,add_iv,scale_iv,mul_iv,minabs,display
A=F(1,40);L=F(1,100);K0=F(60_000_000_000,299_792_458)
ARR=BASE/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
CARD=BASE/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
OUT=BASE/'R93_EXTENSION/R93_EXACT_20x16_ARRAY_LOWER_CERTIFICATE.json'
# Each pre-existing fixed polynomial is selected by name; no optimization in replay.
# Single-mode strictly positive rational thresholds, in V/m.
MODES=((2,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz',F(267,1_000_000)),
       (3,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz',F(168,1_000_000)),
       (4,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz',F(157,1_000_000)),
       (5,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz',F(105,1_000_000)),
       (6,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz',F(36,1_000_000)))

def main():
 start=time.monotonic()
 d=np.load(ARR);f=np.load(CARD)
 assert np.array_equal(d['m_orders'],np.arange(-12,14))
 assert d['E_r'].shape == d['E_phi'].shape == (26,20,16)
 for s in range(1,13):
  # The exact neg-mode sign in the frozen source, not an approximate parity check.
  for label,sgn in (('E_r',-1),('E_phi',1),('E_z',-1)):
   assert np.array_equal(d[label][12-s],sgn*d[label][12+s])
 mr=cardinal_moments(f['rcard_c'],f['rcard_x'],A,F(0),F(1),range(2,39))
 mz=cardinal_moments(f['zcard_c'],f['zcard_x'],L/2,F(-1),F(1),range(0,15))
 pi=pi_iv();k2=(K0**2*pi[0]**2,K0**2*pi[1]**2)
 # Output exactly bounded by input rational; no decimals determine correctness.
 result=[]
 for s,which,_unused in MODES:
  p=t.exact_test(t.WITNESSES[which]);h,k,k1=t.poly_components(p,s)
  D0,D1,D2=t.exact_D(p,h,k,k1,s)
  denom=add_iv(add_iv((D0,D0),scale_iv(k2,D1)),scale_iv(mul_iv(k2,k2),D2))
  assert denom[0]>0
  E_r=d['E_r'][s+12];E_p=d['E_phi'][s+12]
  nr,nz=E_r.shape
  cr=[[(t.asq(E_r[i,j].real),t.asq(E_r[i,j].imag)) for j in range(nz)] for i in range(nr)]
  cp=[[(t.asq(E_p[i,j].real),t.asq(E_p[i,j].imag)) for j in range(nz)] for i in range(nr)]
  cache={}
  def field_moment(which,powr,powz,chi_power):
   key=(which,powr,powz,chi_power)
   if key in cache:return cache[key]
   data=cr if which=='r' else cp
   radial=mr[s+2*powr+chi_power]
   axial=mz[powz]
   total=t.Z
   for i in range(nr):
    for j in range(nz):
     v=2*radial[i]*axial[j]
     if v:total=t.cadd(total,t.cscale(data[i][j],v))
   cache[key]=total
   return total
  cchi=(-t.BETA/(1+t.DELTA*t.DELTA),t.BETA*t.DELTA/(1+t.DELTA*t.DELTA))
  nim=(F(0),F(-s));negone=(F(-1),F(0))
  n0=n1=t.Z
  for (pr,pz),v in h.items():n0=t.cadd(n0,t.cmul(t.cmul(nim,t.cconj(v)),field_moment('r',pr,pz,0)))
  for (pr,pz),v in k.items():n0=t.cadd(n0,t.cmul(t.cmul(negone,t.cconj(v)),field_moment('p',pr,pz,0)))
  for (pr,pz),v in p.items():
   wt=t.cmul(nim,t.cconj(v))
   n1=t.cadd(n1,t.cmul(wt,field_moment('r',pr,pz,0)))
   n1=t.cadd(n1,t.cmul(t.cmul(wt,cchi),field_moment('r',pr,pz,2)))
  for (pr,pz),v in k1.items():
   wt=t.cmul(negone,t.cconj(v))
   n1=t.cadd(n1,t.cmul(wt,field_moment('p',pr,pz,0)))
   n1=t.cadd(n1,t.cmul(t.cmul(wt,cchi),field_moment('p',pr,pz,2)))
  re=add_iv((n0[0],n0[0]),scale_iv(k2,n1[0]))
  im=add_iv((n0[1],n0[1]),scale_iv(k2,n1[1]))
  # Rigorous weak inequality: |N|^2 / D >= |N|^2 / D.upper.
  sq=minabs(re)**2+minabs(im)**2
  # Construct a rational micro-V/m lower strictly under the exact proven ratio.
  ratio=(sq*10**12)/denom[1]
  threshold=F(math.isqrt(ratio.numerator//ratio.denominator)-1,1_000_000)
  assert threshold>0
  assert sq>threshold**2*denom[1],(s,float(sq/denom[1])**.5,float(threshold))
  # public compact rational witness, with margins checked separately.
  lower_re=F(int(minabs(re)*100000),100000)
  lower_im=F(int(minabs(im)*100000),100000)
  Dupper=F(int(denom[1]/F(1_000_000))+1)*1_000_000
  assert Dupper>denom[1]
  assert lower_re**2+lower_im**2>threshold**2*Dupper
  result.append({'mode_pairs':[s,-s], 'test_from_R90':which,
   'per_mode_rational_lower_V_m':str(threshold),
   'numerator_real_interval':[display(x,36) for x in re],
   'numerator_imag_interval':[display(x,36) for x in im],
   'D_interval':[display(x,36) for x in denom],
   'compact_exact_rational_witness':{'abs_re_gt':str(lower_re),'abs_im_gt':str(lower_im),'D_lt':str(Dupper),
   'squared_margin':str(lower_re**2+lower_im**2-threshold**2*Dupper)},
   'single_mode_bound_diagnostic':float(sq/denom[1])**.5})
  print('PASS mode +/-',s,'strict >',threshold,'actual lower diagnostic',float(sq/denom[1])**.5,flush=True)
 glob2=2*sum((F(x['per_mode_rational_lower_V_m'])**2 for x in result),F(0))
 glob=F(math.isqrt((glob2*10**12).numerator//(glob2*10**12).denominator)-1,1_000_000)
 sq_bound=glob2
 assert sq_bound>glob**2
 doc={'version':'R93','timestamp_KST':'2026-11-07', 'frozen_r93_20x16_npz':ARR.name,
  'npz_sha256':hashlib.sha256(ARR.read_bytes()).hexdigest(),
  'frozen_20x16_binary64_cardinal':CARD.name,
  'cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
  'physical_model':'unchanged original R90 30GHz outgoing Maxwell finite cylinder',
  'method':'fixed divergence-free compact polynomial weak tests, exact frozen spline rational moments and exact rational pi bracket',
  'pi_interval':[display(x,50) for x in pi],
  'verified_exact_negative_mode_parity':True,
  'proof_5_positive_mode_and_5_negative_mode_certificates':result,
  'strict_exact_global_lower_bound_V_m':str(glob),
  'global_squared_lower_from_5_pairs_exact_rational':str(sq_bound),
  'global_squared_minus_public_global_lower_squared':str(sq_bound-glob**2),
  'target_1p3e_minus_5_V_m_failed_for_frozen_unmodified_npz':True,
  'does_not_prove_lower_for_R92_corrected_operator_field':True,
  'continuum_upper_for_corrected_executed_array_certified':False,
  'runtime_seconds':round(time.monotonic()-start,3)}
 OUT.write_text(json.dumps(doc,indent=2)+'\n')
 print('GLOBAL CERT PASS:', 'eta >',glob,'V/m', 'seconds',doc['runtime_seconds'],flush=True)
if __name__=='__main__':main()
