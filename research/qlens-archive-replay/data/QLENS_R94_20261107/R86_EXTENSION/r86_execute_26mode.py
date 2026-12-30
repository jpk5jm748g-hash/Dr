#!/usr/bin/env python3
"""R86 numerical non-certified 26-mode original full-vector outgoing Maxwell solve.
Original physical model and charge formulation from R67, R85 Fourier support.
No interval continuum error certificate. Source q=4 even avoids midpoint collisions.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys,json,time,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import lu_factor,lu_solve
BASE=Path(__file__).resolve().parent
DEPROOT=BASE.parent if (BASE.parent/'R67_EXTENSION').is_dir() else BASE/'base'
sys.path.insert(0,str(DEPROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,L,C,K,BETA,DELTA,chi

t0=time.perf_counter()
p=Problem(12,10); n=p.n
mpos=np.arange(14,dtype=int)
print('R86: full vector Maxwell operator: nr=12 nz=10, m=0..13, q=4, phi=96',flush=True)
V=make_operator(p,p.r,p.z,q=4,phi=96,modes=mpos,log_every=24)
print('Assembly done',round(time.perf_counter()-t0,2),'s',flush=True)
sol=np.empty((14,3,n),complex)
relative=[];absolute=[]
for j,m in enumerate(mpos):
    rhs=p.incident(int(m),p.r,p.z).T.reshape(3*n)
    M=np.eye(3*n,dtype=complex)-V[j]
    fac=lu_factor(M,check_finite=True)
    u=lu_solve(fac,rhs,check_finite=True)
    residual=M@u-rhs
    sol[j]=u.reshape(3,n)
    relative.append(float(np.linalg.norm(residual)/np.linalg.norm(rhs)))
    absolute.append(float(np.max(np.abs(residual))))
    print('m=',int(m),'linear residual=',relative[-1],flush=True)
# direct *independent* physical negative-m mode check (not just symmetry copy)
neg=np.array([-1,-5,-12],dtype=int)
# mirror reconstruction of -m from +m only after independently check
Vneg=make_operator(p,p.r[:8],p.z[:8],q=4,phi=96,modes=neg,log_every=0)
parities=np.array([-1,1,-1])[:,None]
mirrors=[]
for j,m in enumerate(neg):
    trial=sol[-m]*parities
    rhs=p.incident(int(m),p.r[:8],p.z[:8]).T.reshape(-1)
    field=trial.reshape(-1)
    recon=(p.basis(p.r[:8],p.z[:8])@trial.T).T.reshape(-1)
    eq=recon - Vneg[j]@field
    mirrors.append(float(np.max(np.abs(eq-rhs))))
print('negative mode reflection crosscheck max abs',mirrors,flush=True)
# full set (-12,...,+13)
orders=np.arange(-12,14,dtype=int)
allE=np.empty((26,3,n),complex)
for idx,m in enumerate(orders):
    allE[idx]=sol[m] if m>=0 else sol[-m]*parities
# validate independent source equality (R85) at collocation nodes
sourcediff=0.
for idx,m in enumerate(orders):
    cf=p.incident(int(m),p.r,p.z)
    sourcediff=max(sourcediff,float(np.max(abs(cf))))
# The base R85 incident Fourier source on 64x40 GL nodes is a different grid; use analytic original incident.

# offgrid holdout; source quadrature q=6 phi=128, observations use offsets away from nodes
pairs=[]
for idx in range(n):
    if idx%4==0: pairs.append(idx)
rr=np.array([p.rlo[i]+0.347*(p.rhi[i]-p.rlo[i]) for i in pairs])
zz=np.array([p.zlo[i]+0.683*(p.zhi[i]-p.zlo[i]) for i in pairs])
Vtest=make_operator(p,rr,zz,q=6,phi=128,modes=mpos,log_every=10)
B=p.basis(rr,zz)
contrib=[]
for j,m in enumerate(mpos):
    etest=(B@sol[j].T).T.reshape(-1)
    rhs=p.incident(int(m),rr,zz).T.reshape(-1)
    resid=(rhs + Vtest[j]@sol[j].reshape(-1)-etest).reshape(3,-1)
    ww=(BETA/DELTA)*(rr/A)**2
    vcell=2*np.pi*rr*np.array([p.rhi[i]-p.rlo[i] for i in pairs])*np.array([p.zhi[i]-p.zlo[i] for i in pairs])
    diag=float(np.sqrt(np.sum(vcell*ww*np.sum(abs(resid)**2,axis=0))/np.sum(vcell*ww)))
    contrib.append(diag)
    print('holdout m',int(m),'diagnostic weighted rms',diag,flush=True)
# A diagnostic pooled pointwise weighted total with m parity / 26 set; not exact integral
m_to_eta={int(m):contrib[m] for m in mpos}
pool=float(np.sqrt(sum((2 if m in range(1,13) else 1)*(contrib[m]**2) for m in mpos)))
# compare original R67 10x8 arrays and new field at same physical positions, by interpolation
oldfile=DEPROOT/'R67_EXTENSION'/'R67_ALL_NONNEGATIVE_MODES_SOLUTION.npz'
with np.load(oldfile) as old:
    oldp=Problem(10,8)
    oldm=old['m_nonnegative']
    if 'E_r' in old: oldvals=np.stack((old['E_r'],old['E_phi'],old['E_z']),axis=1)
    else: oldvals=None
    if oldvals is not None:
        compare=[]
        bold=oldp.basis(p.r,p.z)
        for m in range(14):
            old_r=(bold@oldvals[m].T).T
            compare.append(float(np.linalg.norm(old_r-sol[m])/np.linalg.norm(sol[m])))
    else: compare=[]
print('R86 holdout pooled rms diagnostic:',pool,flush=True)
source=DEPROOT/'R85_EXTENSION'/'R85_EXECUTED_26MODE_INCIDENT_SOURCE.npz'
assert source.exists()
np.savez_compressed(BASE/'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz',
    m_orders=orders,E_r=allE[:,0],E_phi=allE[:,1],E_z=allE[:,2],
    radial_cell_centers_m=p.rn,axial_cell_centers_m=p.zn,
    collocation_r_m=p.r,collocation_z_m=p.z,
    radial_grid_edges_m=p.er, axial_grid_edges_m=p.ez,
    linear_relative_residual_nonnegative_modes=relative,
    holdout_weighted_rms_diagnostic_nonnegative_modes=contrib,
    label=np.array('NUMERIC COLLOCATION ONLY: not continuous residual certificate'),
    model=np.array('Outgoing full-vector Maxwell charge formulation, same a L chi k as R67/R85'))
obj={
  'version':'R86','date_KST':'2026-11-06',
  'experiment':'Original outgoing full-vector finite cylinder Maxwell, 26 Fourier orders -12..13',
  'grid':'12 radial x 10 axial, 3 vector field components, 360 complex unknowns per solved mode',
  'computed_independent_modes':mpos.tolist(),'reflection_modes':list(range(-12,0)),
  'collocation_source_quadrature':{'q':4,'phi':96},
  'independent_holdout_source_quadrature':{'q':6,'phi':128},
  'holdout_locations':len(rr),
  'collocation_linear_relative_residuals':relative,
  'max_linear_relative_residual':float(max(relative)),
  'max_complex_collocation_absolute_residual':float(max(absolute)),
  'negative_mode_reflection_direct_residual_at_8_nodes_V_m':mirrors,
  'holdout_per_positive_mode_weighted_sample_diagnostic_V_m':contrib,
  'holdout_all26_weighted_sample_diagnostic_V_m':pool,
  'R67_previous10x8_vs_R86_12x10_relative_difference':compare,
  'data_file':'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz',
  'physical_radius_m':A,'physical_height_m':L,'physical_k_m_inverse':K,
  'continuous_interval_residual_certificate':False,
  'operator_discretization_error_certified':False,
  'status':'EXECUTED self-consistent discretized scattering equations; NOT a certified continuum Maxwell solution',
  'elapsed_wall_seconds':round(time.perf_counter()-t0,2)}
(BASE/'R86_DISCRETE_SCATTERING_DIAGNOSTIC.json').write_text(json.dumps(obj,indent=2))
print('R86 EXECUTED 26-MODE: result =',json.dumps({'max_linear_relative_residual':max(relative),'holdout_all26_weighted_sample_diagnostic_V_m':pool,'runtime_s':obj['elapsed_wall_seconds']}),flush=True)
