#!/usr/bin/env python3
"""R91 executed DIFFERENT full-vector outgoing-Maxwell 26-mode spline array.

Original R67 physics/charge formulation. New 16x12 grid, higher near-source
quadrature, independent holdout. IMPORTANT: entirely noncertifying continuum
numerical diagnostics: no floating point residual promoted to PDE upper bound.
"""
from pathlib import Path
import sys, os, time, json, hashlib, argparse
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import lu_factor,lu_solve
HERE=Path(__file__).resolve().parent
ROOT=(HERE.parent if (HERE.parent/'R84_EXTENSION').is_dir() else HERE.parent/'QLENS_R90_20261106')
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,L,BETA,DELTA,K,C

parser=argparse.ArgumentParser()
parser.add_argument('--nr',type=int,default=16)
parser.add_argument('--nz',type=int,default=12)
parser.add_argument('--q',type=int,default=6)
parser.add_argument('--phi',type=int,default=128)
parser.add_argument('--qtest',type=int,default=8)
parser.add_argument('--phitest',type=int,default=192)
args=parser.parse_args()
T=time.perf_counter();P=Problem(args.nr,args.nz)
orders=np.arange(-12,14,dtype=int);ms=np.arange(14,dtype=int)
print(f'R91 ORIGINAL FULL MAXWELL numerical 26-mode candidate grid={args.nr}x{args.nz} q={args.q} phi={args.phi}',flush=True)
V=make_operator(P,P.r,P.z,q=args.q,phi=args.phi,modes=ms,log_every=max(8,P.n//8))
print('assembled',time.perf_counter()-T,flush=True)
sol=np.empty((14,3,P.n),complex)
res=[];conds=[]
for j,m in enumerate(ms):
  rhs=P.incident(int(m),P.r,P.z).T.reshape(3*P.n)
  M=np.eye(3*P.n,dtype=complex)-V[j]
  fac=lu_factor(M,check_finite=True)
  u=lu_solve(fac,rhs,check_finite=True)
  sol[j]=u.reshape(3,P.n)
  res.append(float(np.linalg.norm(M@u-rhs)/np.linalg.norm(rhs)))
  conds.append(float(np.linalg.cond(M))) if j in [0,4,8,13] else None
  print('solved m',m,'linear system residual',res[-1],flush=True)
par=np.array([-1.,1.,-1.])[:,None]
E=np.empty((26,3,P.n),complex)
for i,m in enumerate(orders):E[i]=sol[m] if m>=0 else sol[-m]*par
save=HERE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz'
np.savez_compressed(save,
 m_orders=orders,E_r=E[:,0].reshape(26,args.nr,args.nz),E_phi=E[:,1].reshape(26,args.nr,args.nz),E_z=E[:,2].reshape(26,args.nr,args.nz),
 radius_nodes_m=P.rn,z_nodes_m=P.zn,collocation_radius_m=P.r,collocation_z_m=P.z,grid_radial=args.nr,grid_axial=args.nz,
 source_quad=args.q,angular_points=args.phi,linear_relative_residuals=np.asarray(res),
 continuum_residual_certified=np.array(False),physical_radius_m=A,physical_height_m=L,k_m_inverse=K,
 provenance=np.array('New R91 numerical cubic-spline original full-vector Maxwell collocation candidate; NOT an interval-certified continuum solution'))
print('new spatial array SHA256',hashlib.sha256(save.read_bytes()).hexdigest(),flush=True)
# Independent test points at irregular offsets, separated from all midcell collocation nodes.
idx=np.arange(0,P.n,max(1,P.n//32))
rr=P.rlo[idx]+(P.rhi[idx]-P.rlo[idx])*.371
zz=P.zlo[idx]+(P.zhi[idx]-P.zlo[idx])*.619
print('independent holdout points',len(idx),'quadrature',args.qtest,args.phitest,flush=True)
Vtest=make_operator(P,rr,zz,q=args.qtest,phi=args.phitest,modes=ms,log_every=8)
Bt=P.basis(rr,zz)
wt=(BETA/DELTA)*(rr/A)**2*(2*np.pi*rr)*(P.rhi[idx]-P.rlo[idx])*(P.zhi[idx]-P.zlo[idx])
eta=[]
for j,m in enumerate(ms):
  field=(Bt@sol[j].T).T.reshape(-1)
  rhs=P.incident(int(m),rr,zz).T.reshape(-1)
  defect=(rhs+Vtest[j]@sol[j].reshape(-1)-field).reshape(3,-1)
  val=float(np.sqrt(np.sum(wt[None,:]*np.abs(defect)**2)/np.sum(wt)))
  eta.append(val)
  print('m',m,'holdout weighted local RMS',val,flush=True)
# finite-sample values, not a physical global eta_w certified bound
pool=float(np.sqrt(sum((2 if m in range(1,13) else 1)*eta[m]**2 for m in ms)))
out={
 'version':'R91','date_KST':'2026-11-06','model':'physical original full-vector outgoing 30 GHz cylinder, chi=-0.5(r/a)^2/(1+0.03i), no imposed periodic radiation',
 'original_R86_frozen_arrays_unmodified':True,'new_grid':[args.nr,args.nz],'complex_unknowns_per_independent_mode':3*P.n,
 'computed_nonnegative_orders':ms.tolist(),'released_26_orders':orders.tolist(),'negative_parity':par.reshape(3).tolist(),
 'collocation_quadrature':[args.q,args.phi],'holdout_quadrature':[args.qtest,args.phitest],
 'linear_residuals':res,'selected_condition_number_diagnostics':conds,'independent_holdout_locations':len(idx),
 'independent_holdout_per_positive_mode_weighted_local_RMS':eta,'independent_holdout_pooled_weighted_local_RMS_not_global_eta':pool,
 'array_file':save.name,'sha256':hashlib.sha256(save.read_bytes()).hexdigest(),
 'exact_continuum_upper_certified':False,'target_eta_V_m':1.3e-5,'additional_full_continuum_discretization_error_bound_provided':False,
 'runtime_seconds':time.perf_counter()-T,
 'status':'EXECUTED numerical spatial array; continuum target NOT established by collocation or finite holdout.'
}
(HERE/'R91_NEW_SPATIAL_CANDIDATE_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
print('DONE total seconds',time.perf_counter()-T,'independent pooled diagnostic',pool,flush=True)
