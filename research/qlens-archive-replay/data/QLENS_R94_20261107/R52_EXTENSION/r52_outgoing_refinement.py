#!/usr/bin/env python3
"""Refine outgoing cubic point-collocation solution on analytic graded cylinder.
This script reports *mesh sensitivity*, not certified continuum convergence.
"""
import os,json,sys,time
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import gmres,LinearOperator
sys.path.insert(0,str(Path(__file__).parent))
import r52_outgoing_collocation as B
OUT=Path(__file__).parent
h=float(sys.argv[1]) if len(sys.argv)>1 else .00125
nquad=int(sys.argv[2]) if len(sys.argv)>2 else 12
k=B.k;radius=.025; length=.01
nx=int(np.ceil(2*radius/h));ny=nx;nz=int(np.ceil(length/h))
axes=[(np.arange(n)-(n-1)/2)*h for n in (nx,ny,nz)]
X,Y,Z=np.meshgrid(*axes,indexing='ij');R2=X*X+Y*Y
chi=np.where((R2<radius**2)&(abs(Z)<length/2),-.5*R2/radius**2/(1+0.03j),0j)
Ein=np.zeros((*chi.shape,3),complex)
Ein[...,1]=np.exp(1j*k*(.3*X+np.sqrt(1-.3**2)*Z))
points=np.stack((X,Y,Z),axis=-1)
idx=np.flatnonzero((abs(chi)>0).ravel())
B.h=h;B.CHI=chi;B.EIN=Ein;B.shape=chi.shape;B.nx,B.ny,B.nz=chi.shape
B.mask=abs(chi)>0; B.idx=idx; B.nn=len(idx)
B.chi_mask=chi.ravel()[idx]; B.Ein_mask=Ein.reshape(-1,3)[idx]; B.points=points.reshape(-1,3)[idx]
start=time.time(); K=B.create_kernel(nquad)
conv,mv=B.make_operator(K)
rhs=(B.chi_mask[:,None]*B.Ein_mask).ravel()
hist=[]
operator=LinearOperator((3*len(idx),3*len(idx)),matvec=mv,dtype=complex)
sol,info=gmres(operator,rhs,rtol=1.8e-11,atol=0,restart=40,maxiter=30,callback=lambda val:hist.append(float(val)),callback_type='pr_norm')
p=sol.reshape(-1,3); rel=np.linalg.norm(mv(sol)-rhs)/np.linalg.norm(rhs)
s=np.array([.3,0,np.sqrt(1-.3**2)])
f=B.farfield(s,p)
res={'h_m':h,'Gauss_order':nquad,'grid_shape':B.shape,'material_cell_count':len(idx),'GMRES_status':int(info),'GMRES_iter':len(hist),'discrete_linear_relative_residual':float(rel),'far_y_V':[float(f[1].real),float(f[1].imag)],'elapsed_s':time.time()-start}
print(json.dumps(res,indent=2),flush=True)
(OUT/f'R52_OUTGOING_REFINEMENT_H{h:.6f}_Q{nquad}.json').write_text(json.dumps(res,indent=2))
