import json,numpy as np
from scipy.linalg import solve
from r67_vector_26_modes import Problem,make_operator
from pathlib import Path
OUT=Path(__file__).resolve().parent
p=Problem()
s=np.load(OUT/'R67_ALL_NONNEGATIVE_MODES_SOLUTION.npz')
ms=np.array([-1,-4,-8,-13])
v=make_operator(p,p.r,p.z,q=5,phi=160,modes=ms,log_every=0)
res=[]
for j,m in enumerate(ms):
 rhs=p.incident(int(m),p.r,p.z).T.reshape(-1)
 mat=np.eye(3*p.n)-v[j]
 direct=solve(mat,rhs)
 pred=np.stack([-s['E_r'][-m],s['E_phi'][-m],-s['E_z'][-m]]).reshape(-1)
 d=float(np.linalg.norm(direct-pred)/max(np.linalg.norm(direct),1e-300))
 r=float(np.linalg.norm(mat@pred-rhs)/np.linalg.norm(rhs))
 res.append({'m':int(m),'direct_minus_reflection_relative_l2':d,'reflected_field_relative_linear_residual':r})
 print(res[-1])
(OUT/'R67_NEGATIVE_MODE_DIRECT_CROSSCHECK.json').write_text(json.dumps(res,indent=2)+'\n')
