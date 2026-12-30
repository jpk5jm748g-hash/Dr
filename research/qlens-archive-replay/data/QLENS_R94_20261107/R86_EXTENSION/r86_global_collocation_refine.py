#!/usr/bin/env python3
"""R86 numerical weighted least-squares refinement on entire 26-mode set.
Not a continuum residual certificate. Retain independent higher-quadrature holdout.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import sys,json,time
import numpy as np
from scipy.linalg import lstsq
BASE=Path(__file__).resolve().parent
DEPROOT=BASE.parent if (BASE.parent/'R67_EXTENSION').is_dir() else BASE/'base'
sys.path.insert(0,str(DEPROOT/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,make_operator,chi,K,A,L,C,BETA,DELTA

t0=time.perf_counter()
p=Problem(12,10);n=p.n;ms=np.arange(14)
with np.load(BASE/'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz') as z:
    colloc=np.stack([z['E_r'][m+12],z['E_phi'][m+12],z['E_z'][m+12]] for m in []) if False else np.stack((z['E_r'][12:],z['E_phi'][12:],z['E_z'][12:]),axis=1)
# Training two points per cell; alternating diagonals within each cell (not q=4 GL nodes)
rr=np.repeat(p.rlo,2)+np.tile([0.226,0.773],n)*np.repeat(p.rhi-p.rlo,2)
zz=np.repeat(p.zlo,2)+np.tile([0.227,0.774],n)*np.repeat(p.zhi-p.zlo,2)
B=p.basis(rr,zz)
V=make_operator(p,rr,zz,q=4,phi=96,modes=ms,log_every=40)
N=len(rr)
# weight each 3-vector component equally; normalize per-pseudo-cell
cellw=np.repeat((p.rhi-p.rlo)*(p.zhi-p.zlo),2)*2*np.pi*rr*(BETA/DELTA)*(rr/A)**2
weighted=np.sqrt(cellw)/np.sqrt(np.sum(cellw))
base=np.zeros((3*N,3*n),complex)
for k in range(3):base[k*N:(k+1)*N,k*n:(k+1)*n]=B
new=np.empty((14,3,n),complex);fit=[];impr=[]
for j,m in enumerate(ms):
    D=base-V[j]
    F=p.incident(int(m),rr,zz).T.reshape(3*N)
    wt=np.tile(weighted,3)
    uf,_,rank,_=lstsq(D*wt[:,None],F*wt,lapack_driver='gelsy')
    fit_resid=float(np.linalg.norm((D@uf-F)*wt))
    prior=float(np.linalg.norm((D@colloc[j].reshape(3*n)-F)*wt))
    new[j]=uf.reshape(3,n);fit.append(fit_resid);impr.append(prior/fit_resid)
    print('m',int(m),'training prev',prior,' new',fit_resid,' factor',impr[-1],flush=True)
# independent holdout; same points as original R86
pairs=[idx for idx in range(n) if idx%4==0]
rv=np.array([p.rlo[i]+0.347*(p.rhi[i]-p.rlo[i]) for i in pairs])
zv=np.array([p.zlo[i]+0.683*(p.zhi[i]-p.zlo[i]) for i in pairs])
Vtest=make_operator(p,rv,zv,q=6,phi=128,modes=ms,log_every=10)
Bt=p.basis(rv,zv)
w_hold=(BETA/DELTA)*(rv/A)**2*2*np.pi*rv*np.array([p.rhi[i]-p.rlo[i] for i in pairs])*np.array([p.zhi[i]-p.zlo[i] for i in pairs])
weights=np.sqrt(w_hold)/np.sqrt(np.sum(w_hold))
oldres=[];newres=[]
for j,m in enumerate(ms):
  F=p.incident(int(m),rv,zv).T.reshape(3*len(rv))
  test=np.zeros((3*len(rv),3*n),complex)
  for k in range(3):test[k*len(rv):(k+1)*len(rv),k*n:(k+1)*n]=Bt
  D=test-Vtest[j]
  wt=np.tile(weights,3)
  old=float(np.linalg.norm((D@colloc[j].reshape(3*n)-F)*wt))
  newr=float(np.linalg.norm((D@new[j].reshape(3*n)-F)*wt))
  oldres.append(old);newres.append(newr)
  print('holdout m',int(m),'old',old,'new',newr,flush=True)
mult=np.array([1]+[2]*12+[1])
oldtotal=float(np.sqrt(np.dot(mult,np.square(oldres))))
newtotal=float(np.sqrt(np.dot(mult,np.square(newres))))
# reflection
allm=np.arange(-12,14)
parity=np.array([-1,1,-1])[:,None]
full=np.empty((26,3,n),complex)
for j,m in enumerate(allm):full[j]=new[m] if m>=0 else new[-m]*parity
np.savez_compressed(BASE/'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz',
 m_orders=allm,E_r=full[:,0],E_phi=full[:,1],E_z=full[:,2],
 r_nodes=p.rn,z_nodes=p.zn,
 rlo=p.rlo,rhi=p.rhi,zlo=p.zlo,zhi=p.zhi,
 training_weighted_residual_positive_mode=fit,
 holdout_positive_mode=newres,
 label=np.array('Not interval-certified full Maxwell residual'))
obj={'version':'R86','type':'EXPERIMENTAL NUMERICAL ONLY',
 'nr':12,'nz':10,'unknowns_per_mode':360,
 'computed_nonnegative_modes':ms.tolist(),'negative_by_reflection':list(range(-12,0)),
 'training_points':N,'holdout_points':len(rv),
 'qtrain':4,'phitrain':96,'qholdout':6,'phiholdout':128,
 'training_weighted_rms_per_mode_V_m':fit,
 'training_improvement_ratio':impr,
 'holdout_before_per_mode_V_m':oldres,'holdout_after_per_mode_V_m':newres,
 'holdout_total_before_V_m':oldtotal,'holdout_total_after_V_m':newtotal,
 'continuous_operator_interval_error_certified':False,
 'full_global_residual_certified':False,
 'elapsed_wall_s':time.perf_counter()-t0,
 'comments':'Independent sample locations and quadrature. Holdout norm uses finite sample weights, not exact global L2.'}
(BASE/'R86_26MODE_LSQ_DIAGNOSTIC.json').write_text(json.dumps(obj,indent=2))
print('RESULT',oldtotal,newtotal,'seconds',time.perf_counter()-t0,flush=True)
