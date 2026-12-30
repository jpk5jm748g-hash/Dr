#!/usr/bin/env python3
"""Q-LENS R94: executed Fourier witness deflation (NOT Chebyshev correction).
The analytic Maxwell weak functional is evaluated using exact spline moments,
and a least-Euclidean-norm rank-one adjustment is applied to E_r/E_phi in
m=+/-2..6. Exact rational replay is performed by a separate checker.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json
import numpy as np
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'R90_EXTENSION'),str(ROOT/'R87_EXTENSION')]
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments
DATA=ROOT/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
CARD=ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
OUT=ROOT/'QLENS_R94_EXECUTED_26MODE_WEAK_DEFLECTION.npz'
REPORT=ROOT/'R94_EXTENSION/R94_NUMERICAL_WEAK_DEFLECTION.json'
A=F(1,40);L=F(1,100)

def cc(z):return complex(float(z[0]),float(z[1]))

def make_row(s,which,mr,mz):
 p=t.exact_test(t.WITNESSES[which]);h,k,k1=t.poly_components(p,s)
 nr,nz=20,16
 ar=np.zeros((nr,nz),dtype=complex);ap=np.zeros_like(ar)
 chi=complex(-0.5/(1+0.03**2),0.5*0.03/(1+0.03**2))
 k2=(2*np.pi*30e9/299792458)**2
 for field,coeff,scale,withchi in [('r',h,-1j*s,False),('p',k,-1,False),('r',p,-1j*s,True),('p',k1,-1,True)]:
  if not coeff:continue
  fac=(k2 if withchi else 1)*scale
  target=ar if field=='r' else ap
  for (pr,pz),v in coeff.items():
   rad=np.asarray([float(q) for q in mr[s+2*pr]])
   if withchi:rad=rad+chi*np.asarray([float(q) for q in mr[s+2*pr+2]])
   ax=np.asarray([float(q) for q in mz[pz]])
   target[:,:]+=fac*cc(t.cconj(v))*2*rad[:,None]*ax[None,:]
 return ar,ap

def main():
 d=np.load(DATA);f=np.load(CARD)
 mr=cardinal_moments(f['rcard_c'],f['rcard_x'],A,F(0),F(1),range(2,45))
 mz=cardinal_moments(f['zcard_c'],f['zcard_x'],L/2,F(-1),F(1),range(0,18))
 fields={k:d[k].copy() for k in ('E_r','E_phi','E_z')}
 entries=[]
 for s,which in [(2,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(3,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),(4,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(5,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),(6,'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz')]:
  ar,ap=make_row(s,which,mr,mz)
  idx=s+12
  n_before=np.sum(ar*fields['E_r'][idx]+ap*fields['E_phi'][idx])
  den=float(np.sum(abs(ar)**2+abs(ap)**2));assert den>0
  fields['E_r'][idx]+=-n_before*np.conjugate(ar)/den
  fields['E_phi'][idx]+=-n_before*np.conjugate(ap)/den
  for k,sgn in [('E_r',-1),('E_phi',+1),('E_z',-1)]:fields[k][12-s]=sgn*fields[k][12+s]
  n_after=np.sum(ar*fields['E_r'][idx]+ap*fields['E_phi'][idx])
  entries.append(dict(s=s,source=which,initial_numerator_abs=float(abs(n_before)),new_numerator_abs=float(abs(n_after)),euclidean_correction_norm=float(abs(n_before)/den**.5),squared_coefficient_row_norm=den))
  print('m',s,'weak numerator',abs(n_before),'to',abs(n_after),'correction l2',abs(n_before)/den**.5,flush=True)
 assert np.array_equal(fields['E_z'],d['E_z'])
 np.savez_compressed(OUT,m_orders=d['m_orders'],E_r=fields['E_r'],E_phi=fields['E_phi'],E_z=fields['E_z'],radius_nodes_m=d['radius_nodes_m'],z_nodes_m=d['z_nodes_m'],source_array_sha256=np.array(hashlib.sha256(DATA.read_bytes()).hexdigest()),witness_deflated_modes=np.array([2,3,4,5,6],dtype=int),
  continuum_residual_upper_certified=np.array(False),is_4659_continuum_chebyshev_evaluation=np.array(False),method=np.array('Executed minimal Euclidean-norm cancellation of five fixed divergence-free weak Maxwell functionals; not a global residual upper certificate'))
 report=dict(version='R94',type='executed_finite_dimensional_weak_projection',array_sha256=hashlib.sha256(OUT.read_bytes()).hexdigest(),parent_sha256=hashlib.sha256(DATA.read_bytes()).hexdigest(),entries=entries,continuum_residual_upper_certified=False,R92_exact_Chebyshev_applied=False)
 REPORT.write_text(json.dumps(report,indent=2)+'\n')
 print('SAVED',OUT,'sha256',report['array_sha256'])
if __name__=='__main__':main()
