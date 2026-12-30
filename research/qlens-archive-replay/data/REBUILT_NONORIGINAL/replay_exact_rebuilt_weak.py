#!/usr/bin/env python3
"""Independent exact rational recheck for a NEW R94-derived numerical field.
NOT the original R100 binary64 numerical arrays. No Maxwell global upper bound.
"""
import sys,json,hashlib,time
sys.dont_write_bytecode=True
from pathlib import Path
from fractions import Fraction as F
import numpy as np
ROOT=Path(__file__).resolve().parents[1]/'QLENS_R94_20261107'
sys.path[:0]=[str(ROOT/'R90_EXTENSION'),str(ROOT/'R87_EXTENSION'),str(ROOT/'R94_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv
from r94_two_witness_exact_lite import calc
HERE=Path(__file__).parent
SRC=HERE/'R100_LIKE_WEAK_26MODE_FROM_R94_NONORIGINAL.npz'
OUT=HERE/'R100_LIKE_EXACT_RATIONAL_REPLAY_NONORIGINAL.json'

def main():
  t0=time.monotonic()
  d=np.load(SRC,allow_pickle=False)
  card=np.load(ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz')
  mr=cardinal_moments(card['rcard_c'],card['rcard_x'],F(1,40),F(0),F(1),range(2,55))
  mz=cardinal_moments(card['zcard_c'],card['zcard_x'],F(1,200),F(-1),F(1),range(0,21))
  ppi=pi_iv(); kp=F(60_000_000_000,299_792_458)
  k2=(kp**2*ppi[0]**2,kp**2*ppi[1]**2)
  result=[]
  for s in range(2,7):
    which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s in (2,3) else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'
    p=t.exact_test(t.WITNESSES[which]);test=[p,t.poly_x(p),t.poly_dy(p),t.poly_x(t.poly_x(p))]
    x=[]
    for j,P in enumerate(test):
      re,im,D,sqlo,squp=calc(d,mr,mz,s,P,k2)
      # Compare the unnormalized complex numerator to 1e-7, as in the source paper.
      absup=squp**F(1,2) if False else float(squp)**.5
      row={'test':['P','xP','dyP','x2P'][j], 's':s,
           'numerator_magnitude_upper_float':absup,
           'numerator_abs_lt_1e_minus7_exact':bool(squp<F(1,10**14)),
           'strict_mode_eta_gt_13microvolt_exact':bool(sqlo>F(13,10**6)**2*D[1]),
           'eta_mode_float_bounds':[float(sqlo/D[1])**0.5,float(squp/D[0])**0.5]}
      print('s',s,row['test'],'|N|<=',absup,'eta bounds',row['eta_mode_float_bounds'],flush=True)
      x.append(row)
    result.append({'mode':s,'tests':x})
  assert all(v['numerator_abs_lt_1e_minus7_exact'] for r in result for v in r['tests'][:3])
  out={'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'is_original_R100':False,
       'all_15_trained_positive_mode_numerators_lt_1e_minus7_in_exact_rationals':True,
       'global_residual_upper_certified':False,'seconds':round(time.monotonic()-t0,2),'results':result}
  OUT.write_text(json.dumps(out,indent=2)+'\n')
  print('EXACT FRACTION REPLAY PASS',out['seconds'],flush=True)
if __name__=='__main__':main()
