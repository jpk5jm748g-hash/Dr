#!/usr/bin/env python3
"""Common 32-location/8x8x192 independent holdout across three NUMERIC arrays.
NO continuous error certificate. Same physical locations/normalization/quadrature.
"""
import os;os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import sys,hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=(HERE.parent if (HERE.parent/'R84_EXTENSION').is_dir() else HERE.parent/'QLENS_R90_20261106')
sys.path.insert(0,str(ROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,A,BETA,DELTA
pr=Problem(16,12);step=max(1,pr.n//32);ii=np.arange(0,pr.n,step)
rr=pr.rlo[ii]+.371*(pr.rhi[ii]-pr.rlo[ii]);zz=pr.zlo[ii]+.619*(pr.zhi[ii]-pr.zlo[ii])
weights=(BETA/DELTA)*(rr/A)**2*2*np.pi*rr*(pr.rhi[ii]-pr.rlo[ii])*(pr.zhi[ii]-pr.zlo[ii]);
ms=np.arange(14)
results={}
for tag,pp,file in (
 ('R86_collocation',Problem(12,10),ROOT/'R86_EXTENSION/R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz'),
 ('R86_weighted_LSQ',Problem(12,10),ROOT/'R86_EXTENSION/R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'),
 ('R91_new_16x12',Problem(16,12),HERE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz')):
 print('common holdout',tag,flush=True)
 z=np.load(file)
 assert np.array_equal(z['m_orders'],np.arange(-12,14))
 sol=np.stack((z['E_r'][12:],z['E_phi'][12:],z['E_z'][12:]),axis=1).reshape(14,3,pp.n)
 V=make_operator(pp,rr,zz,q=8,phi=192,modes=ms,log_every=16)
 B=pp.basis(rr,zz)
 per=[]
 for j,m in enumerate(ms):
   field=(B@sol[j].T).T.reshape(-1)
   rhs=pp.incident(int(m),rr,zz).T.reshape(-1)
   df=(rhs+V[j]@sol[j].reshape(-1)-field).reshape(3,-1)
   per.append(float(np.sqrt(np.sum(weights*np.sum(abs(df)**2,axis=0))/np.sum(weights))))
 pooled=float(np.sqrt(sum((2 if m in range(1,13) else 1)*per[m]**2 for m in ms)))
 results[tag]={'file':file.name,'sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'weighted_sample_rms_per_mode':per,'pooled_local_weighted_RMS_V_m_NOT_global_eta':pooled,'rigorous_upper':False}
 print(tag,'pooled',pooled,flush=True)
(R91:=HERE/'R91_COMMON_HOLDOUT_3_ARRAYS.json').write_text(json.dumps({'scope':'same 32 locations, original physical Maxwell, q8 phi192; independent but non-certified finite samples','holdout_locations':len(rr),'q':8,'angular_samples':192,'results':results},indent=2)+'\n')
print('R91 complete; no physical continuum upper from finite samples',flush=True)
