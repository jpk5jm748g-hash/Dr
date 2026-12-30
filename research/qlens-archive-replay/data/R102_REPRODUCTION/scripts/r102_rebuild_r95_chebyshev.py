#!/usr/bin/env python3
"""Independent executable R95-style restoration of the 26-mode DISCRETE Chebyshev field.

Data origin: user's R94 original two-witness 20x16 binary64 field.
Both grids are numerical 5500th-Chebyshev finite-dimensional corrections, NOT
continuous Maxwell B, NOT byte-identical to missing original R95 files.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,time
import numpy as np
from scipy.linalg import eigh,solve
HERE=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('QLENS_R102_ROOT',HERE.parent.parent))
DIR=ROOT/'QLENS_R94_20261107'
OUT=Path(os.environ.get('QLENS_R102_RESULTS',HERE.parent/'results'));OUT.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(DIR/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,chi,A,BETA,DELTA
SRC=DIR/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz'
N=5500

def main():
 tic=time.monotonic(); src=np.load(SRC,allow_pickle=False); hi=Problem(20,16)
 assert np.array_equal(src['radius_nodes_m'],hi.rn)
 assert np.array_equal(src['z_nodes_m'],hi.zn)
 outcomes=[]
 for nr,nz in ((12,8),(20,16)):
  grid=Problem(nr,nz); modes=np.arange(14)
  basis=hi.basis(grid.r,grid.z) if (nr,nz)!=(20,16) else np.eye(hi.n)
  pos0=np.stack([np.stack([(basis@src[k][12+m].ravel()).reshape(nr,nz) for k in ('E_r','E_phi','E_z')]) for m in modes])
  print('BUILD DISCRETE MAXWELL',nr,nz,'q3 phi64',flush=True)
  V=make_operator(grid,grid.r,grid.z,q=3,phi=64,modes=modes,log_every=0)
  vol=2*np.pi*grid.r*(grid.rhi-grid.rlo)*(grid.zhi-grid.zlo)
  sqrtW=np.sqrt((BETA/DELTA)*(grid.r/A)**2)
  sh=np.tile(np.sqrt(vol),3); wd=np.tile(sqrtW,3);cd=np.tile(chi(grid.r),3)
  positive=[]; records=[]
  for m in modes:
   mat=np.eye(3*grid.n,dtype=complex)-V[m]
   inc=grid.incident(int(m),grid.r,grid.z).T.reshape(-1)
   old=pos0[m].reshape(-1)
   qb=sh*cd/wd
   b=1j*(sh*wd)[:,None]*mat*(1/qb)[None,:]
   c=1j*sh*wd*inc; q0=qb*old;d=c-b@q0
   H=b@b.conj().T
   vals,U=eigh(H,check_finite=False)
   lam_min=float(vals[0]);lam_max=float(vals[-1]);assert lam_min>0
   alpha=0.8*lam_min;beta=1.2*lam_max
   t=np.clip((beta+alpha-2*vals)/(beta-alpha),-1,1)
   phase=np.cos(N*np.arccos(t))
   K=np.arccosh((beta+alpha)/(beta-alpha))
   logden=np.logaddexp(N*K,-N*K)-np.log(2.)
   pn=phase*np.exp(-logden)
   dq=b.conj().T@(U@(((1-pn)/vals)*(U.conj().T@d)))
   field=(q0+dq)/qb
   exact=solve(mat,inc,assume_a='gen',check_finite=True)
   rr=np.linalg.norm(mat@field-inc)/max(np.linalg.norm(inc),1e-30)
   dr=np.linalg.norm(field-exact)/max(np.linalg.norm(exact),1e-30)
   positive.append(field.reshape(3,nr,nz))
   records.append({'m':int(m),'relative_discrete_residual':float(rr),'relative_direct_solve_difference':float(dr),
                   'float_spectral_interval':[alpha,beta], 'min_float_eigen':lam_min,'max_float_eigen':lam_max})
   print('mode',m,'discrete_res',rr,'direct_relative',dr,flush=True)
  pos=np.asarray(positive); out=np.empty((26,3,nr,nz),complex)
  for i,m in enumerate(range(-12,14)):
   out[i]=pos[m] if m>=0 else pos[-m]*np.array([-1,1,-1])[:,None,None]
  assert np.all(np.isfinite(out))
  name=f'R102_R95_5500_DISCRETE_CHEB_26MODE_{nr}x{nz}_RECREATED.npz';path=OUT/name
  np.savez_compressed(path,m_orders=np.arange(-12,14),E_r=out[:,0],E_phi=out[:,1],E_z=out[:,2],
    radius_nodes_m=grid.rn,z_nodes_m=grid.zn,polynomial_degree=np.array(N),quadrature_q=np.array(3),angular_points=np.array(64),
    R94_source_sha256=np.array(hashlib.sha256(SRC.read_bytes()).hexdigest()),
    provenance=np.array('New R102 computation from R94 original; NOT bitwise restoration of lost R95'),
    actual_discrete_operator_executed=np.array(True),
    actual_continuous_green_operator_executed=np.array(False),is_original_R95=np.array(False),
    certified_continuum_residual_upper=np.array(False))
  audit={'grid':[nr,nz],'signed_modes':26,'independent_modes':14,'polynomial_degree':N,
    'R94_source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
    'output_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
    'max_relative_discrete_residual':max(q['relative_discrete_residual'] for q in records),
    'max_direct_relative_difference':max(q['relative_direct_solve_difference'] for q in records),
    'exact_original_R95_recovered':False,'continuum_residual_upper_certified':False,'mode_audit':records}
  (OUT/f'R102_R95_5500_{nr}x{nz}_AUDIT.json').write_text(json.dumps(audit,indent=2)+'\n')
  outcomes.append(audit)
  del V
 print('TOTAL TIME',time.monotonic()-tic,'OUTPUTS',len(outcomes),flush=True)
if __name__=='__main__': main()
