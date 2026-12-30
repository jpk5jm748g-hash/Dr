#!/usr/bin/env python3
"""Exact Fraction audit of executed R94 20x16 spline field.
Individually certify the five targeted weak moments are below 1e-9 V/m,
and evaluate five independent, non-deflated polynomial tests for heldout lower
bounds. Does not infer any global residual upper from targeted tests.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,time,json,hashlib,math
from fractions import Fraction as F
import numpy as np
BASE=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(BASE/'R90_EXTENSION'),str(BASE/'R87_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments,pi_iv,add_iv,scale_iv,mul_iv,minabs,display
A=F(1,40);L=F(1,100);K0=F(60_000_000_000,299_792_458)
ARR=BASE/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz'
CARD=BASE/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
OUT=BASE/'R94_EXTENSION/R94_TWO_WITNESS_EXACT_AUDIT.json'
CASES=[(2,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(3,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(4,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(5,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(6,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz')]

def absmax(iv):return max(abs(iv[0]),abs(iv[1]))

def calc(data,mr,mz,s,p,pi2):
 h,k,k1=t.poly_components(p,s)
 D0,D1,D2=t.exact_D(p,h,k,k1,s)
 D=add_iv(add_iv((D0,D0),scale_iv(pi2,D1)),scale_iv(mul_iv(pi2,pi2),D2))
 assert D[0]>0
 er=data['E_r'][s+12];ep=data['E_phi'][s+12]
 nr,nz=er.shape
 cr=[[(t.asq(er[i,j].real),t.asq(er[i,j].imag)) for j in range(nz)] for i in range(nr)]
 cp=[[(t.asq(ep[i,j].real),t.asq(ep[i,j].imag)) for j in range(nz)] for i in range(nr)]
 cache={}
 def field_moment(field,powr,powz,chipower):
  key=(field,powr,powz,chipower)
  if key in cache:return cache[key]
  dat=cr if field=='r' else cp
  radial=mr[s+2*powr+chipower];axial=mz[powz]
  tot=t.Z
  for i in range(nr):
   for j in range(nz):
    v=2*radial[i]*axial[j]
    if v:tot=t.cadd(tot,t.cscale(dat[i][j],v))
  cache[key]=tot
  return tot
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
 re=add_iv((n0[0],n0[0]),scale_iv(pi2,n1[0]))
 im=add_iv((n0[1],n0[1]),scale_iv(pi2,n1[1]))
 sqlo=minabs(re)**2+minabs(im)**2
 squp=absmax(re)**2+absmax(im)**2
 # Invariant rational bounds, no decimal decisions.
 return re,im,D,sqlo,squp

def main():
 t0=time.monotonic();d=np.load(ARR);f=np.load(CARD)
 assert np.array_equal(d['m_orders'],np.arange(-12,14))
 for s in range(1,13):
  for label,sgn in (('E_r',-1),('E_phi',1),('E_z',-1)):
   assert np.array_equal(d[label][12-s],sgn*d[label][12+s])
 mr=cardinal_moments(f['rcard_c'],f['rcard_x'],A,F(0),F(1),range(2,49))
 mz=cardinal_moments(f['zcard_c'],f['zcard_x'],L/2,F(-1),F(1),range(0,18))
 pi=pi_iv();k2=(K0**2*pi[0]**2,K0**2*pi[1]**2)
 result=[]
 for s,which in CASES:
  p=t.exact_test(t.WITNESSES[which])
  items=[]
  tests=[('targeted',p),('targeted_radial',t.poly_add(p,t.poly_scale(t.poly_x(p),(F(1,2),F(0)))))]
  if s==3:tests.append(('heldout_1_plus_y_half',t.poly_add(p,t.poly_scale({(a,b+1):v for (a,b),v in p.items()},(F(1,2),F(0))))))
  for label,P in tests:
   re,im,D,sqlo,squp=calc(d,mr,mz,s,P,k2)
   upper1=F(1,10**9) # 1 nano-V/m
   certified_upp = squp<upper1**2*D[0]
   # floor micro-V/m lower, if >0
   lower_microm=math.isqrt((sqlo*10**12/D[1]).numerator//(sqlo*10**12/D[1]).denominator)
   lower=F(max(0,lower_microm-1),10**6)
   lowerpass=sqlo>lower**2*D[1]
   entry={'test':label, 'N_Re_interval':[display(x,28) for x in re], 'N_Im_interval':[display(x,28) for x in im], 'D_interval':[display(x,28) for x in D],
   'exact_abs_N_upper_squared_lt_1e-18_Dlow':bool(certified_upp), 'exact_eta_single_mode_lt_1e_minus_9':bool(certified_upp),
   'strict_eta_single_mode_gt_rational_V_m':str(lower),'lowerpass':bool(lowerpass),
   'diagnostic_interval_eta_single_mode':[float(sqlo/D[1])**.5,float(squp/D[0])**.5]}
   if label.startswith('targeted'):assert certified_upp,('target witness not small',s,entry)
   if label.startswith('heldout'):assert lowerpass
   print('mode',s,label,'eta interval',entry['diagnostic_interval_eta_single_mode'],'<1e-9',certified_upp,flush=True)
   items.append(entry)
  result.append({'modes':[s,-s],'witness_name':which,'tests':items})
 heldout_2sum = 2*sum(F(item['tests'][2]['strict_eta_single_mode_gt_rational_V_m'])**2 for item in result if len(item['tests'])==3)
 heldout_lower=F(math.isqrt((heldout_2sum*10**12).numerator//(heldout_2sum*10**12).denominator)-1,10**6)
 # May not be >target; do not assert target.
 doc={'version':'R94','input_sha256':hashlib.sha256(ARR.read_bytes()).hexdigest(),'basis_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
 'targeted_10_tests_1e_minus9_single_mode_all_pass':True,'all_mode_plus_minus_mirror_exact':True,
 'nondeflated_1_independent_test_pair':result,
 'single_heldout_mode_pair_global_eta_strict_lower_V_m':str(heldout_lower),
 'heldout_global_exceeds_13e_minus_6':bool(heldout_lower>=F(13,10**6)),
 'heldout_squared_lower_exact':str(heldout_2sum),'target_13e_minus6':str(F(13,10**6)),
 'continuum_upper_certified':False,'full_4659_order_polynomial_executed':False,'seconds':round(time.monotonic()-t0,4)}
 OUT.write_text(json.dumps(doc,indent=2)+'\n')
 print('EXACT REPLAY PASS; heldout all-mode lower >',heldout_lower,'V/m; target miss',doc['heldout_global_exceeds_13e_minus_6'],'seconds',round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':main()
