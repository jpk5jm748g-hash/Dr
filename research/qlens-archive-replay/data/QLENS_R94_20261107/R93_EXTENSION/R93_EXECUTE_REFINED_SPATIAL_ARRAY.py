#!/usr/bin/env python3
"""R93 independent full-vector physical Maxwell numerical candidate.
20x16 spline grid, 6^2 source Gauss, 128 azimuth samples.
Independent off-grid diagnostics at R91's exact same 32 test locations,
8^2 Gauss and 192 azimuth samples. Does NOT certify continuous L2 residual.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys, time, json, hashlib
import numpy as np
from scipy.linalg import lu_factor,lu_solve
BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,L,BETA,DELTA,K

def main():
 t=time.monotonic();P=Problem(20,16);old=Problem(16,12)
 orders=np.arange(-12,14); modes=np.arange(14)
 print('R93 ASSEMBLY START 20x16 q=6 phi=128',flush=True)
 V=make_operator(P,P.r,P.z,q=6,phi=128,modes=modes,log_every=40)
 print('R93 ASSEMBLY FINISHED',round(time.monotonic()-t,2),flush=True)
 sol=np.empty((14,3,P.n),complex); res=[]
 for m in modes:
  rhs=P.incident(int(m),P.r,P.z).T.reshape(3*P.n)
  mat=np.eye(3*P.n,dtype=complex)-V[m]
  u=lu_solve(lu_factor(mat,check_finite=True),rhs,check_finite=True)
  sol[m]=u.reshape(3,P.n)
  e=np.linalg.norm(mat@u-rhs)/np.linalg.norm(rhs)
  res.append(float(e))
  print('mode',m,'relative solved residual',e,flush=True)
 E=np.empty((26,3,P.n),dtype=np.complex128)
 for i,m in enumerate(orders):E[i]=sol[m] if m>=0 else sol[-m]*np.array([-1,1,-1])[:,None]
 save=BASE/'R93_REFINED_26MODE_20x16_SPATIAL_CANDIDATE.npz'
 np.savez_compressed(save,m_orders=orders,E_r=E[:,0].reshape(26,P.nr,P.nz),E_phi=E[:,1].reshape(26,P.nr,P.nz),E_z=E[:,2].reshape(26,P.nr,P.nz),
  radius_nodes_m=P.rn,z_nodes_m=P.zn,source_quad=np.array(6),angular_points=np.array(128),
  frozen_16x12_initial_array_sha256=np.array(hashlib.sha256((BASE/'R91_EXTENSION/R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz').read_bytes()).hexdigest()),
  linear_relative_residuals=np.asarray(res),continuum_residual_certified=np.array(False),
  provenance='New independent 20x16 sampled physical full-vector outgoing Maxwell candidate; NOT exact-continuum Chebyshev correction and NOT global upper certificate')
 print('SAVED',save,'sha256',hashlib.sha256(save.read_bytes()).hexdigest(),flush=True)
 # identical common locations from R91 previous 16x12 holdout protocol
 idx=np.arange(0,old.n,max(1,old.n//32))
 rr=old.rlo[idx]+(old.rhi[idx]-old.rlo[idx])*.371
 zz=old.zlo[idx]+(old.zhi[idx]-old.zlo[idx])*.619
 print('START INDEPENDENT HOLDOUT q8 phi192 at SAME 32 R91 positions',flush=True)
 Vtest=make_operator(P,rr,zz,q=8,phi=192,modes=modes,log_every=8)
 Bt=P.basis(rr,zz)
 wt=(BETA/DELTA)*(rr/A)**2*(2*np.pi*rr)*(old.rhi[idx]-old.rlo[idx])*(old.zhi[idx]-old.zlo[idx])
 etas=[]
 for m in modes:
  fields=(Bt@sol[m].T).T.reshape(-1)
  rhs=P.incident(int(m),rr,zz).T.reshape(-1)
  defect=(rhs+Vtest[m]@sol[m].reshape(-1)-fields).reshape(3,-1)
  val=float(np.sqrt(np.sum(wt[None,:]*abs(defect)**2)/np.sum(wt)))
  etas.append(val)
  print('independent mode',m,'diagnostic',val,flush=True)
 pooled=float(np.sqrt(sum((2 if m in range(1,13) else 1)*etas[m]**2 for m in modes)))
 doc={'version':'R93','numerical_model':'physical full-vector outgoing Maxwell charge formulation; finite-cylinder original 30 GHz',
  'grid':[P.nr,P.nz],'source_quad':6,'angular_points':128,'independent_holdout_locations_same_as_R91':len(idx),
  'independent_holdout_quad':8,'independent_holdout_azimuth_points':192,
  'modes':orders.tolist(),'positive_mode_solve_relative_residuals':res,
  'positive_mode_holdout_local_RMS':etas,'holdout_pooled_local_RMS_not_global_eta':pooled,
  'baseline_R91_common_holdout_local_RMS_not_global_eta':0.0039433195648843605,
  'change_fraction_vs_R91_diagnostic':pooled/0.0039433195648843605-1,
  'new_array_sha256':hashlib.sha256(save.read_bytes()).hexdigest(),'new_array_file':save.name,
  'continuum_global_upper_bound_certified':False,
  'exact_R92_Chebyshev_operator_action_executed':False,
  'runtime_seconds':time.monotonic()-t}
 (BASE/'R93_NUMERICAL_REFINED_ARRAY_REPORT.json').write_text(json.dumps(doc,indent=2)+'\n')
 print('PASS numerical completion, pooled diagnostic',pooled,'seconds',doc['runtime_seconds'],flush=True)
if __name__=='__main__':main()
