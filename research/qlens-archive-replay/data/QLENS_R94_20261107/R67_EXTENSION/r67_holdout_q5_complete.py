"""Independent spatial holdout diagnostic; no interval error enclosure."""
from pathlib import Path
import json,numpy as np
from r67_vector_26_modes import Problem,make_operator,BETA,DELTA,A,C
ROOT=Path(__file__).resolve().parent
p=Problem();s=np.load(ROOT/'R67_LEAST_SQUARES_ALL_MODES_SOLVED.npz')
ms=s['m_nonnegative'];u=np.stack([s[k] for k in ['E_r','E_phi','E_z']],axis=1)
# Different 2x2 off-grid points than Gauss nodes used in fitting
x=np.array([0.25,0.75]);w=np.array([.5,.5])
r=[];z=[];vol=[]
for i in range(p.n):
 for ir in range(2):
  for iz in range(2):
   rv=p.rlo[i]+(p.rhi[i]-p.rlo[i])*x[ir]
   zv=p.zlo[i]+(p.zhi[i]-p.zlo[i])*x[iz]
   r.append(rv);z.append(zv)
   vol.append(2*np.pi*rv*(p.rhi[i]-p.rlo[i])*(p.zhi[i]-p.zlo[i])*w[ir]*w[iz])
r=np.array(r);z=np.array(z);vol=np.array(vol);B=p.basis(r,z)
res=[]
for q,phi in [(5,160)]:
 print('holdout source quadrature',q,phi,flush=True)
 V=make_operator(p,r,z,q=q,phi=phi,modes=ms,log_every=80)
 etas=[];allw=[]
 for j,m in enumerate(ms):
  f=u[j].reshape(3*p.n)
  ec=(B@u[j].T).T.reshape(-1)
  rhs=p.incident(int(m),r,z).T.reshape(-1)
  residual=(rhs+V[j]@f-ec).reshape(3,-1)
  energy=float(np.sum(vol[None,:]*(BETA/DELTA)*(r[None,:]/A)**2 *abs(residual)**2)/C)
  etas.append(float(np.sqrt(energy)))
  allw.append((1 if m==0 else 2)*energy)
 eta=float(np.sqrt(sum(allw)))
 print('allm eta',eta, 'permode',etas,flush=True)
 res.append({'source_q':q,'source_phi':phi,'holdout_N':len(r),'holdout_nodes':[0.25,0.75],'approx_equal_weights':True,'eta_27_modes_V_m':eta,'eta_nonnegative':etas,'is_rigorous_global_bound':False})
(ROOT/'R67_SPATIAL_HOLDOUT_CHECK.json').write_text(json.dumps(res,indent=2)+'\n')
