#!/usr/bin/env python3
"""Executed two-test complex least-norm projection per azimuthal mode.
This is a finite-dimensional correction of two Maxwell weak moments, NOT the
R92 continuum Chebyshev operator. Exact audit is in r94_two_witness_exact.py.
"""
from pathlib import Path
import os,sys,json,hashlib
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'R90_EXTENSION'),str(ROOT/'R87_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments
BASE=ROOT/'R94_EXTENSION'
CARD=ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
SOURCE=ROOT/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
OUT=ROOT/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz'
A=F(1,40);L=F(1,100)

def cf(z):return complex(float(z[0]),float(z[1]))
def row(s,p,mr,mz):
 h,k,k1=t.poly_components(p,s)
 nr,nz=20,16
 ar=np.zeros((nr,nz),complex);ap=np.zeros_like(ar)
 chi=-0.5/(1+0.03**2)*(1-1j*0.03)
 k2=(2*np.pi*30e9/299792458)**2
 for field,pol,weight,ch in [('r',h,-1j*s,False),('p',k,-1,False),('r',p,-1j*s,True),('p',k1,-1,True)]:
  coeff=ar if field=='r' else ap
  for (pr,pz),v in pol.items():
   r=np.array([float(x) for x in mr[s+2*pr]])
   if ch:r=r+chi*np.array([float(x) for x in mr[s+2*pr+2]])
   z=np.array([float(x) for x in mz[pz]])
   coeff+=2*weight*(k2 if ch else 1)*cf(t.cconj(v))*r[:,None]*z[None,:]
 return np.concatenate((ar.ravel(),ap.ravel()))

def main():
 d=np.load(SOURCE);f=np.load(CARD)
 mr=cardinal_moments(f['rcard_c'],f['rcard_x'],A,F(0),F(1),range(2,51))
 mz=cardinal_moments(f['zcard_c'],f['zcard_x'],L/2,F(-1),F(1),range(0,18))
 out={k:d[k].copy() for k in ('E_r','E_phi','E_z')};records=[]
 for s,which in [(2,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(3,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(4,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(5,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(6,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz')]:
  p=t.exact_test(t.WITNESSES[which]);p_rad=t.poly_add(p,t.poly_scale(t.poly_x(p),(F(1,2),F(0))))
  AA=np.stack([row(s,P,mr,mz) for P in (p,p_rad)])
  e=np.concatenate([out['E_r'][s+12].ravel(),out['E_phi'][s+12].ravel()]);v=AA@e
  gram=AA@AA.conj().T
  coeff=np.linalg.solve(gram,v);de=-AA.conj().T@coeff
  ee=e+de;nv=AA@ee
  assert np.linalg.norm(nv)<1e-8
  out['E_r'][s+12]=ee[:320].reshape(20,16);out['E_phi'][s+12]=ee[320:].reshape(20,16)
  for key,sign in [('E_r',-1),('E_phi',1),('E_z',-1)]:out[key][12-s]=sign*out[key][12+s]
  records.append({'s':s,'initial_weak_num_norm':float(np.linalg.norm(v)),'after_weak_num_norm':float(np.linalg.norm(nv)),'correction_coeff_norm':float(np.linalg.norm(de)),'weak_gram_condition':float(np.linalg.cond(gram))})
  print('mode',s,'before',np.linalg.norm(v),'after',np.linalg.norm(nv),'corr',np.linalg.norm(de),'cond',np.linalg.cond(gram),flush=True)
 np.savez_compressed(OUT,m_orders=d['m_orders'],E_r=out['E_r'],E_phi=out['E_phi'],E_z=out['E_z'],radius_nodes_m=d['radius_nodes_m'],z_nodes_m=d['z_nodes_m'],source_array_sha256=np.array(hashlib.sha256(SOURCE.read_bytes()).hexdigest()),witness_modes=np.array([2,3,4,5,6]),witness_family=np.array(['original','times_1_plus_x_over_2']),
  continuum_residual_upper_certified=np.array(False),is_R92_Chebyshev_evaluation=np.array(False))
 report={'version':'R94','source_array_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'output_array_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),'summary':records,'continuum_global_residual_upper_certified':False,'R92_Chebyshev_4659_executed':False}
 (BASE/'R94_TWO_WITNESS_NUMERICAL_AUDIT.json').write_text(json.dumps(report,indent=2)+'\n')
 print('SAVED',OUT,report['output_array_sha256'])
if __name__=='__main__':main()
